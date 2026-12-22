#include "alloc_faults.h"

#include <stddef.h>
#include <stdlib.h>
#if defined(_WIN32)
#include <malloc.h>
#endif

static int fail_at;
static int count;
static int live;

/** @brief Counts one allocation. Returns 1 if it must fail. */
static int next_fails(void) { return ++count == fail_at; }

static void* track(void* ptr)
{
	if (ptr) live++;
	return ptr;
}

void pvda_test_alloc_fail_at(int n)
{
	fail_at = n;
	count   = 0;
}

int pvda_test_alloc_has_failed(void) { return fail_at > 0 && count >= fail_at; }

int pvda_test_alloc_get_count(void) { return count; }

int pvda_test_alloc_get_live(void) { return live; }

// =============================================
// |                                           |
// |     Host memory (see CMakeLists.txt)      |
// |                                           |
// =============================================

void* pvda_test_malloc(size_t size);
void* pvda_test_calloc(size_t n, size_t size);
void pvda_test_free(void* ptr);

void* pvda_test_malloc(size_t size) { return next_fails() ? NULL : track(malloc(size)); }

void* pvda_test_calloc(size_t n, size_t size) { return next_fails() ? NULL : track(calloc(n, size)); }

void pvda_test_free(void* ptr)
{
	if (ptr) live--;
	free(ptr);
}

#if defined(_WIN32)
void* pvda_test_aligned_malloc(size_t size, size_t alignment);
void pvda_test_aligned_free(void* ptr);

void* pvda_test_aligned_malloc(size_t size, size_t alignment)
{
	return next_fails() ? NULL : track(_aligned_malloc(size, alignment));
}

void pvda_test_aligned_free(void* ptr)
{
	if (ptr) live--;
	_aligned_free(ptr);
}
#else
void* pvda_test_aligned_alloc(size_t alignment, size_t size);

void* pvda_test_aligned_alloc(size_t alignment, size_t size)
{
	return next_fails() ? NULL : track(aligned_alloc(alignment, size));
}
#endif
