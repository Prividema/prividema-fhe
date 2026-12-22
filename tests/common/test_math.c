#include <inttypes.h>
#include <math.h>
#include <stdint.h>

#include "common/math_internal.h"
#include "pvda_test.h"
#include "test_utils.h"

// Tests of the math helpers: modular inverse, torus distances, rounded-up division and ceil(log2).

// =============================================
// |                                           |
// |                 pvdai_i64_invert_mod                   |
// |                                           |
// =============================================

/** @brief (x * y) mod m with x possibly negative (m <= INT64_MAX). */
static uint64_t mul_mod(int64_t x, uint64_t y, uint64_t m)
{
	int64_t xr = x % (int64_t)m;
	if (xr < 0) xr += (int64_t)m;
	return pvda_test_mulmod((uint64_t)xr, y, m);
}

PVDA_TEST(pvdai_i64_invert_mod, small_primes_every_residue)
{
	static const int64_t primes[] = {2, 3, 5, 7, 13, 257};
	for (size_t i = 0; i < sizeof(primes) / sizeof(primes[0]); ++i)
		for (int64_t x = 1; x < primes[i]; ++x)
		{
			uint64_t inv = pvdai_i64_invert_mod(x, primes[i]);
			PVDA_ASSERT(PVDA_LT(u64, inv, (uint64_t)primes[i]));
			PVDA_ASSERT_MSG(PVDA_EQ(u64, mul_mod(x, inv, primes[i]), 1), "x = %" PRId64 " mod %" PRId64, x, primes[i]);
		}
}

PVDA_TEST(pvdai_i64_invert_mod, random_residues_of_primes)
{
	uint64_t primes[] = {3, 5, 7, 13, 6701, 7793, 2147483647};

	for (size_t i = 0; i < sizeof(primes) / sizeof(primes[0]); ++i)
	{
		uint64_t pi = primes[i];
		for (size_t r = 0; r < 100; ++r)
		{
			uint64_t x = 1 + pvda_test_rand64() % (pi - 1);

			uint64_t x_inv = pvdai_i64_invert_mod(x, pi);
			uint64_t prd   = (x * x_inv) % pi;

			PVDA_ASSERT(PVDA_EQ(u64, prd, 1));
		}
	}
}

PVDA_TEST(pvdai_i64_invert_mod, composite_modulus_and_large_values)
{
	// Coprime pairs, including the 32-bit Montgomery radix and a 62-bit modulus
	PVDA_ASSERT(PVDA_EQ(u64, mul_mod(7, pvdai_i64_invert_mod(7, 1 << 20), 1 << 20), 1));
	PVDA_ASSERT(
	    PVDA_EQ(u64, mul_mod(2147483647, pvdai_i64_invert_mod(2147483647, INT64_C(1) << 32), INT64_C(1) << 32), 1));
	const int64_t big = (INT64_C(1) << 61) - 1;  // Mersenne prime
	PVDA_ASSERT(PVDA_EQ(u64, mul_mod(123456789, pvdai_i64_invert_mod(123456789, big), big), 1));
	// x = 1 and x = mod - 1 are their own inverses
	PVDA_ASSERT(PVDA_EQ(u64, pvdai_i64_invert_mod(1, 97), 1));
	PVDA_ASSERT(PVDA_EQ(u64, pvdai_i64_invert_mod(96, 97), 96));
}

PVDA_TEST(pvdai_i64_invert_mod, input_outside_of_the_ring)
{
	// x is reduced modulo mod first: negative and larger-than-mod inputs give the inverse of their residue
	PVDA_ASSERT(PVDA_EQ(u64, pvdai_i64_invert_mod(-1, 7), 6));
	PVDA_ASSERT(PVDA_EQ(u64, pvdai_i64_invert_mod(-3, 7), pvdai_i64_invert_mod(4, 7)));
	PVDA_ASSERT(PVDA_EQ(u64, pvdai_i64_invert_mod(8, 7), 1));
	PVDA_ASSERT(PVDA_EQ(u64, pvdai_i64_invert_mod(7 * 1000 + 3, 7), pvdai_i64_invert_mod(3, 7)));
	PVDA_ASSERT(PVDA_EQ(u64, pvdai_i64_invert_mod(-(7 * 1000 + 3), 7), pvdai_i64_invert_mod(4, 7)));
}

// =============================================
// |                                           |
// |             Torus distances               |
// |                                           |
// =============================================

PVDA_TEST(pvdai_rnx_get_torus_distance, basic_and_wrap_around)
{
	PVDA_ASSERT(PVDA_EQ(dbl, pvdai_rnx_get_torus_distance(0.25, 0.25), 0.0));
	PVDA_ASSERT(PVDA_EQ(dbl, pvdai_rnx_get_torus_distance(0.1, 0.3), pvdai_rnx_get_torus_distance(0.3, 0.1)));
	PVDA_ASSERT(fabs(pvdai_rnx_get_torus_distance(0.1, 0.3) - 0.2) < 1e-15);
	// Shortest way goes through 0 = 1
	PVDA_ASSERT(fabs(pvdai_rnx_get_torus_distance(0.05, 0.95) - 0.1) < 1e-15);
	// Opposite points are at the maximal distance 1/2
	PVDA_ASSERT(PVDA_EQ(dbl, pvdai_rnx_get_torus_distance(0.0, 0.5), 0.5));
	PVDA_ASSERT(PVDA_EQ(dbl, pvdai_rnx_get_torus_distance(0.75, 0.25), 0.5));
}

PVDA_TEST(pvdai_rnx_get_torus_distance, integer_parts_are_ignored)
{
	PVDA_ASSERT(PVDA_EQ(dbl, pvdai_rnx_get_torus_distance(3.0, -2.0), 0.0));
	PVDA_ASSERT(fabs(pvdai_rnx_get_torus_distance(-0.25, 0.75)) < 1e-15);
	PVDA_ASSERT(fabs(pvdai_rnx_get_torus_distance(10.1, -3.1) - 0.2) < 1e-12);
}

PVDA_TEST(pvdai_tnx_get_torus_distance, basic_and_wrap_around)
{
	PVDA_ASSERT(PVDA_EQ(u64, pvdai_tnx_get_torus_distance(0, 0), 0));
	PVDA_ASSERT(PVDA_EQ(u64, pvdai_tnx_get_torus_distance(5, 2), 3));
	PVDA_ASSERT(PVDA_EQ(u64, pvdai_tnx_get_torus_distance(2, 5), 3));
	// Through 0: 2^64 - 1 and 1 are 2 apart
	PVDA_ASSERT(PVDA_EQ(u64, pvdai_tnx_get_torus_distance(UINT64_MAX, 1), 2));
	PVDA_ASSERT(PVDA_EQ(u64, pvdai_tnx_get_torus_distance(1, UINT64_MAX), 2));
	// Opposite points: distance 2^63 both ways
	PVDA_ASSERT(PVDA_EQ(u64, pvdai_tnx_get_torus_distance(0, UINT64_C(1) << 63), UINT64_C(1) << 63));
	PVDA_ASSERT(PVDA_EQ(u64, pvdai_tnx_get_torus_distance(UINT64_C(1) << 62, UINT64_C(3) << 62), UINT64_C(1) << 63));
}

// =============================================
// |                                           |
// |            Rounded-up division            |
// |                                           |
// =============================================

PVDA_TEST(round_up_div, u64)
{
	PVDA_ASSERT(PVDA_EQ(u64, pvdai_u64_div_round_up(0, 7), 0));
	PVDA_ASSERT(PVDA_EQ(u64, pvdai_u64_div_round_up(14, 7), 2));
	PVDA_ASSERT(PVDA_EQ(u64, pvdai_u64_div_round_up(15, 7), 3));
	PVDA_ASSERT(PVDA_EQ(u64, pvdai_u64_div_round_up(1, 1), 1));
	PVDA_ASSERT(PVDA_EQ(u64, pvdai_u64_div_round_up(63, 64), 1));
	// No overflow close to the maximum
	PVDA_ASSERT(PVDA_EQ(u64, pvdai_u64_div_round_up(UINT64_MAX, 2), UINT64_C(1) << 63));
	PVDA_ASSERT(PVDA_EQ(u64, pvdai_u64_div_round_up(UINT64_MAX, UINT64_MAX), 1));
	PVDA_ASSERT(PVDA_EQ(u64, pvdai_u64_div_round_up(UINT64_MAX - 1, UINT64_MAX), 1));
}

PVDA_TEST(round_up_div, i32_all_signs)
{
	PVDA_ASSERT(PVDA_EQ(i32, pvdai_i32_div_round_up(0, 3), 0));
	PVDA_ASSERT(PVDA_EQ(i32, pvdai_i32_div_round_up(7, 3), 3));
	PVDA_ASSERT(PVDA_EQ(i32, pvdai_i32_div_round_up(6, 3), 2));
	// ceil of negative quotients
	PVDA_ASSERT(PVDA_EQ(i32, pvdai_i32_div_round_up(-7, 3), -2));
	PVDA_ASSERT(PVDA_EQ(i32, pvdai_i32_div_round_up(-6, 3), -2));
	PVDA_ASSERT(PVDA_EQ(i32, pvdai_i32_div_round_up(-4, 2), -2));
	PVDA_ASSERT(PVDA_EQ(i32, pvdai_i32_div_round_up(7, -3), -2));
	PVDA_ASSERT(PVDA_EQ(i32, pvdai_i32_div_round_up(-7, -3), 3));
	// No overflow close to the maximum
	PVDA_ASSERT(PVDA_EQ(i32, pvdai_i32_div_round_up(INT32_MAX, 2), (INT32_MAX / 2) + 1));
	PVDA_ASSERT(PVDA_EQ(i32, pvdai_i32_div_round_up(INT32_MAX, INT32_MAX), 1));
}

// =============================================
// |                                           |
// |               pvdai_u64_get_log2_ceil               |
// |                                           |
// =============================================

PVDA_TEST(pvdai_u64_get_log2_ceil, values)
{
	PVDA_ASSERT(PVDA_EQ(u64, pvdai_u64_get_log2_ceil(0), 0));
	PVDA_ASSERT(PVDA_EQ(u64, pvdai_u64_get_log2_ceil(1), 0));
	PVDA_ASSERT(PVDA_EQ(u64, pvdai_u64_get_log2_ceil(2), 1));
	PVDA_ASSERT(PVDA_EQ(u64, pvdai_u64_get_log2_ceil(3), 2));
	PVDA_ASSERT(PVDA_EQ(u64, pvdai_u64_get_log2_ceil(4), 2));
	PVDA_ASSERT(PVDA_EQ(u64, pvdai_u64_get_log2_ceil(5), 3));
	for (int b = 1; b < 64; ++b)
	{
		PVDA_ASSERT(PVDA_EQ(u64, pvdai_u64_get_log2_ceil(UINT64_C(1) << b), (uint64_t)b));
		PVDA_ASSERT(PVDA_EQ(u64, pvdai_u64_get_log2_ceil((UINT64_C(1) << b) + 1), (uint64_t)b + 1));
	}
	PVDA_ASSERT(PVDA_EQ(u64, pvdai_u64_get_log2_ceil(UINT64_MAX), 64));
}
