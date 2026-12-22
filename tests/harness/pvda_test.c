#include "pvda_test.h"

#include <errno.h>
#include <inttypes.h>
#include <setjmp.h>
#include <stdarg.h>
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>

/** @brief Implemented in capture.c: stops a capture in progress, if any. */
void pvdat_capture_abort(void);

// =============================================
// |              Runner state                 |
// =============================================

enum { PVDAT_PASS, PVDAT_FAIL, PVDAT_SKIP };

static jmp_buf pvdat_jump;           // where a failed assertion returns to
static int pvdat_status;             // outcome of the test being run
static uint64_t pvdat_run_seed;      // seed of the whole run
static uint64_t pvdat_stream;        // state of the current test's random stream
static char pvdat_detail[512];       // values recorded by the last failed comparison
static const char* pvdat_suite;      // current test
static const char* pvdat_name;       //
static long pvdat_param_index = -1;  // current parameter set, -1 for a plain test

typedef union pvdat_block {
	union pvdat_block* next;
	long long align_int;
	long double align_float;
	void* align_ptr;
} PvdatBlock;

static PvdatBlock* pvdat_blocks;  // memory of the current test, see pvda_test_alloc

// =============================================
// |              Randomness                   |
// =============================================

static uint64_t splitmix64(uint64_t* state)
{
	uint64_t z = (*state += UINT64_C(0x9E3779B97F4A7C15));
	z          = (z ^ (z >> 30)) * UINT64_C(0xBF58476D1CE4E5B9);
	z          = (z ^ (z >> 27)) * UINT64_C(0x94D049BB133111EB);
	return z ^ (z >> 31);
}

static uint64_t fnv1a(const char* s, uint64_t h)
{
	for (; *s; ++s) h = (h ^ (unsigned char)*s) * UINT64_C(0x100000001B3);
	return h;
}

uint64_t pvda_test_seed(void) { return pvdat_run_seed; }

uint64_t pvda_test_rand64(void) { return splitmix64(&pvdat_stream); }

void pvda_test_rand_bytes(void* buf, size_t n)
{
	unsigned char* p = buf;
	while (n > 0)
	{
		uint64_t w  = pvda_test_rand64();
		size_t take = n < 8 ? n : 8;
		for (size_t i = 0; i < take; ++i) p[i] = (unsigned char)(w >> (8 * i));
		p += take;
		n -= take;
	}
}

/** @brief Seeds the stream of a test from the run seed, the test name and the parameter set. */
void pvdat_stream_reset(void)
{
	uint64_t h   = fnv1a(pvdat_suite, UINT64_C(0xCBF29CE484222325));
	h            = fnv1a("/", h);
	h            = fnv1a(pvdat_name, h);
	pvdat_stream = pvdat_run_seed ^ h ^ ((uint64_t)(pvdat_param_index + 1) * UINT64_C(0xD1B54A32D192ED03));
	(void)splitmix64(&pvdat_stream);
}

/** @brief A fresh seed for runs that don't set one: time, CPU time and an address (randomized by ASLR). */
static uint64_t fresh_seed(void)
{
	uint64_t s = (uint64_t)time(NULL);
	s ^= (uint64_t)clock() << 32;
	s ^= (uint64_t)(uintptr_t)&s;
	return splitmix64(&s);
}

// =============================================
// |              Assertions                   |
// =============================================

static void print_test_id(FILE* f)
{
	fprintf(f, "%s/%s", pvdat_suite, pvdat_name);
	if (pvdat_param_index >= 0) fprintf(f, "[%ld]", pvdat_param_index);
}

int pvdat_detail_clear(void)
{
	pvdat_detail[0] = '\0';
	return 0;
}

_Noreturn void pvdat_fail(const char* file, int line, const char* expr, const char* fmt, ...)
{
	pvdat_capture_abort();
	fflush(stdout);
	fprintf(stderr, "%s:%d: assertion failed: %s\n", file, line, expr);
	if (pvdat_detail[0]) fprintf(stderr, "    %s\n", pvdat_detail);
	if (fmt)
	{
		va_list args;
		va_start(args, fmt);
		fprintf(stderr, "    ");
		vfprintf(stderr, fmt, args);
		fprintf(stderr, "\n");
		va_end(args);
	}
	pvdat_status = PVDAT_FAIL;
	longjmp(pvdat_jump, 1);
}

_Noreturn void pvdat_skip(const char* file, int line, const char* fmt, ...)
{
	pvdat_capture_abort();
	fflush(stdout);
	va_list args;
	va_start(args, fmt);
	fprintf(stderr, "%s:%d: skipped: ", file, line);
	vfprintf(stderr, fmt, args);
	fprintf(stderr, "\n");
	va_end(args);
	pvdat_status = PVDAT_SKIP;
	longjmp(pvdat_jump, 1);
}

void pvdat_log(const char* fmt, ...)
{
	va_list args;
	va_start(args, fmt);
	fprintf(stderr, "    [log] ");
	vfprintf(stderr, fmt, args);
	fprintf(stderr, "\n");
	va_end(args);
}

static const char* op_str(PvdatOp op)
{
	switch (op)
	{
		case PVDAT_OP_EQ:
			return "==";
		case PVDAT_OP_NE:
			return "!=";
		case PVDAT_OP_LT:
			return "<";
		case PVDAT_OP_LE:
			return "<=";
		case PVDAT_OP_GT:
			return ">";
		case PVDAT_OP_GE:
			return ">=";
	}
	return "?";
}

#define PVDAT_APPLY(op, a, b)           \
	((op) == PVDAT_OP_EQ   ? (a) == (b) \
	 : (op) == PVDAT_OP_NE ? (a) != (b) \
	 : (op) == PVDAT_OP_LT ? (a) < (b)  \
	 : (op) == PVDAT_OP_LE ? (a) <= (b) \
	 : (op) == PVDAT_OP_GT ? (a) > (b)  \
	                       : (a) >= (b))

// Defines pvdat_cmp_<tag>: compares, and on failure records "expected ea op eb, got va vs vb".
#define PVDAT_DEFINE_CMP(tag, type, fmt, cast)                                                                     \
	int pvdat_cmp_##tag(type a, type b, PvdatOp op, const char* ea, const char* eb)                                \
	{                                                                                                              \
		if (PVDAT_APPLY(op, a, b)) return 1;                                                                       \
		snprintf(pvdat_detail, sizeof(pvdat_detail), "%s %s %s: got " fmt " and " fmt, ea, op_str(op), eb, cast a, \
		         cast b);                                                                                          \
		return 0;                                                                                                  \
	}

PVDAT_DEFINE_CMP(int, int, "%d", (int))
PVDAT_DEFINE_CMP(i32, int32_t, "%" PRId32, (int32_t))
PVDAT_DEFINE_CMP(i64, int64_t, "%" PRId64, (int64_t))
PVDAT_DEFINE_CMP(u32, uint32_t, "%" PRIu32, (uint32_t))
PVDAT_DEFINE_CMP(u64, uint64_t, "%" PRIu64, (uint64_t))
PVDAT_DEFINE_CMP(sz, size_t, "%zu", (size_t))
PVDAT_DEFINE_CMP(dbl, double, "%.17g", (double))
PVDAT_DEFINE_CMP(ptr, const void*, "%p", (const void*))

int pvdat_near(double a, double b, double eps, const char* ea, const char* eb)
{
	double d = a > b ? a - b : b - a;
	if (d <= eps) return 1;
	snprintf(pvdat_detail, sizeof(pvdat_detail), "|%s - %s| <= %.17g: got %.17g and %.17g (difference %.17g)", ea, eb,
	         eps, a, b, d);
	return 0;
}

// =============================================
// |              Memory                       |
// =============================================

void* pvda_test_alloc(size_t n)
{
	PvdatBlock* block = n <= SIZE_MAX - sizeof(PvdatBlock) ? calloc(1, sizeof(PvdatBlock) + n) : NULL;
	PVDA_ASSERT_MSG(block != NULL, "cannot allocate %zu bytes", n);
	block->next  = pvdat_blocks;
	pvdat_blocks = block;
	return block + 1;
}

static void free_blocks(void)
{
	while (pvdat_blocks)
	{
		PvdatBlock* next = pvdat_blocks->next;
		free(pvdat_blocks);
		pvdat_blocks = next;
	}
}

// =============================================
// |              Runner                       |
// =============================================

/** @brief Glob match with '*' only. */
static int glob_match(const char* pat, const char* s)
{
	if (*pat == '\0') return *s == '\0';
	if (*pat == '*') return glob_match(pat + 1, s) || (*s && glob_match(pat, s + 1));
	return *s == *pat && glob_match(pat + 1, s + 1);
}

static int matches(const PvdaTestEntry* t, const char* filter)
{
	if (!filter) return 1;
	char id[256];
	snprintf(id, sizeof(id), "%s/%s", t->suite, t->name);
	return glob_match(filter, id);
}

/**
 * @brief Runs one test body; a failed assertion or a skip longjmps back here. No local variable lives across
 * setjmp, so none can be clobbered by the longjmp.
 */
static void run_guarded(void (*run)(void*), void* param)
{
	if (setjmp(pvdat_jump) == 0) run(param);
}

/** @brief Runs one test (one parameter set) and returns its status. */
static int run_one(const PvdaTestEntry* t, void* param, long param_index)
{
	pvdat_suite       = t->suite;
	pvdat_name        = t->name;
	pvdat_param_index = param_index;
	pvdat_status      = PVDAT_PASS;
	pvdat_stream_reset();

	// Written before the test runs, to name the test that crashes
	printf("[ RUN  ] ");
	print_test_id(stdout);
	printf("\n");
	fflush(stdout);

	clock_t start = clock();
	run_guarded(t->run, param);
	// A test that captured a stream and never read it back must not swallow the rest of the output
	pvdat_capture_abort();
	free_blocks();
	double ms = 1000.0 * (double)(clock() - start) / CLOCKS_PER_SEC;

	fflush(stdout);
	FILE* out = pvdat_status == PVDAT_FAIL ? stderr : stdout;
	fprintf(out, "%s ", pvdat_status == PVDAT_PASS ? "[  OK  ]" : pvdat_status == PVDAT_FAIL ? "[ FAIL ]" : "[ SKIP ]");
	print_test_id(out);
	fprintf(out, " (%.0f ms)\n", ms);
	if (pvdat_status == PVDAT_FAIL)
	{
		const char* backend = getenv("PVDA_TEST_BACKEND");
		fprintf(stderr, "    replay: %s%s%s--seed 0x%016" PRIx64 " --filter '%s/%s'\n",
		        backend ? "PVDA_TEST_BACKEND=" : "", backend ? backend : "", backend ? " " : "", pvdat_run_seed,
		        t->suite, t->name);
	}
	fflush(out);
	return pvdat_status;
}

static void usage(const char* prog)
{
	printf("usage: %s [--list] [--filter <suite/name glob>] [--seed <n>]\n", prog);
	printf("  The seed can also be set with the PVDA_TEST_SEED environment variable.\n");
	printf("  Exit status: 0 if every test passed, 1 if one failed, 2 on usage error or no matching test,\n");
	printf("  77 if every matching test was skipped.\n");
}

int pvdat_main(int argc, char** argv, const PvdaTestEntry* tests, size_t n_tests)
{
	const char* filter = NULL;
	const char* seed   = getenv("PVDA_TEST_SEED");
	int list           = 0;

	for (int i = 1; i < argc; ++i)
	{
		if (strcmp(argv[i], "--list") == 0)
			list = 1;
		else if (strcmp(argv[i], "--filter") == 0 && i + 1 < argc)
			filter = argv[++i];
		else if (strcmp(argv[i], "--seed") == 0 && i + 1 < argc)
			seed = argv[++i];
		else
		{
			usage(argv[0]);
			return strcmp(argv[i], "--help") == 0 ? 0 : 2;
		}
	}

	if (list)
	{
		for (size_t i = 0; i < n_tests; ++i)
			if (matches(&tests[i], filter)) printf("%s/%s\n", tests[i].suite, tests[i].name);
		return 0;
	}

	if (seed)
	{
		char* end;
		errno          = 0;
		pvdat_run_seed = strtoull(seed, &end, 0);
		if (*seed == '\0' || *end != '\0' || errno == ERANGE || strchr(seed, '-'))
		{
			fprintf(stderr, "invalid seed: %s\n", seed);
			return 2;
		}
	}
	else
		pvdat_run_seed = fresh_seed();
	printf("seed: 0x%016" PRIx64 "\n", pvdat_run_seed);

	size_t run = 0, failed = 0, skipped = 0;
	for (size_t i = 0; i < n_tests; ++i)
	{
		const PvdaTestEntry* t = &tests[i];
		if (!matches(t, filter)) continue;
		if (!t->params)
		{
			int st = run_one(t, NULL, -1);
			++run;
			failed += st == PVDAT_FAIL;
			skipped += st == PVDAT_SKIP;
			continue;
		}
		PvdaTestParamTable table = t->params();
		if (table.count == 0)
		{
			printf("[ SKIP ] %s/%s: no parameter set\n", t->suite, t->name);
			++run;
			++skipped;
			continue;
		}
		for (size_t p = 0; p < table.count; ++p)
		{
			int st = run_one(t, (char*)table.items + p * table.item_size, (long)p);
			++run;
			failed += st == PVDAT_FAIL;
			skipped += st == PVDAT_SKIP;
		}
	}

	printf("%zu run, %zu failed, %zu skipped (seed 0x%016" PRIx64 ")\n", run, failed, skipped, pvdat_run_seed);
	if (run == 0)
	{
		fprintf(stderr, "no test matches%s%s\n", filter ? " " : "", filter ? filter : "");
		return 2;
	}
	if (failed) return 1;
	if (skipped == run) return 77;
	return 0;
}
