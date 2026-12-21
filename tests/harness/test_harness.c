// Self-tests of the harness. Suites named xfail_* must fail: CTest inverts their result.

#include <stdint.h>
#include <stdio.h>
#include <string.h>

#include "pvda_test.h"

PVDA_TEST(harness, comparisons_pass)
{
	PVDA_ASSERT(1 + 1 == 2);
	PVDA_ASSERT_MSG(2 > 1, "two is %d", 2);
	PVDA_ASSERT(PVDA_EQ(u64, UINT64_MAX, UINT64_MAX));
	PVDA_ASSERT(PVDA_NE(i64, -1, 1));
	PVDA_ASSERT(PVDA_LT(int, -3, 3));
	PVDA_ASSERT(PVDA_LE(i32, 3, 3));
	PVDA_ASSERT(PVDA_GT(u32, 4u, 3u));
	PVDA_ASSERT(PVDA_GE(sz, (size_t)4, (size_t)4));
	PVDA_ASSERT(PVDA_EQ(dbl, 0.5, 0.5));
	PVDA_ASSERT(PVDA_NEAR(0.1 + 0.2, 0.3, 1e-15));
	PVDA_ASSERT(PVDA_EQ(ptr, NULL, NULL));
}

PVDA_TEST(harness, same_seed_same_stream)
{
	// The stream depends only on the run seed and the test: two draws differ, and restarting it repeats them
	uint64_t a = pvda_test_rand64();
	uint64_t b = pvda_test_rand64();
	unsigned char bytes[13];
	pvda_test_rand_bytes(bytes, sizeof(bytes));
	PVDA_ASSERT(PVDA_NE(u64, a, b));

	pvdat_stream_reset();
	PVDA_ASSERT(PVDA_EQ(u64, pvda_test_rand64(), a));
	PVDA_ASSERT(PVDA_EQ(u64, pvda_test_rand64(), b));
	unsigned char again[13];
	pvda_test_rand_bytes(again, sizeof(again));
	PVDA_ASSERT(memcmp(bytes, again, sizeof(bytes)) == 0);
}

PVDA_TEST(harness, stdout_capture)
{
	pvda_test_capture_stdout();
	printf("hello %d", 42);
	PVDA_ASSERT(strcmp(pvda_test_captured_stdout(), "hello 42") == 0);
	// Still readable after the capture ended
	PVDA_ASSERT(strcmp(pvda_test_captured_stdout(), "hello 42") == 0);
}

static PvdaTestParamTable sizes(void)
{
	static int n[] = {1, 2, 4};
	return PVDA_TEST_PARAMS(n);
}

PVDA_TEST_P(harness, parameterized, int, sizes)
{
	PVDA_ASSERT_MSG(*param > 0 && (*param & (*param - 1)) == 0, "n = %d", *param);
}

PVDA_TEST(harness, skip) { PVDA_SKIP("skipping is reported, not failed"); }

PVDA_TEST(xfail_harness, failed_comparison) { PVDA_ASSERT(PVDA_EQ(u64, 1, 2)); }

PVDA_TEST(xfail_harness, failed_assert_message) { PVDA_ASSERT_MSG(0, "value %d", 7); }

PVDA_TEST(xfail_harness, failure_during_capture)
{
	pvda_test_capture_stdout();
	printf("not shown");
	PVDA_ASSERT(0);
}

PVDA_TEST_P(xfail_harness, one_parameter_fails, int, sizes) { PVDA_ASSERT(PVDA_NE(int, *param, 2)); }
