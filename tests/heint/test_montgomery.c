#include <inttypes.h>
#include <stdint.h>

#include "heint/montgomery_private.h"
#include "pvda_test.h"
#include "test_utils.h"

// Tests of the Montgomery arithmetic (radix R = 2^32), checked against plain 128-bit modular arithmetic.

// Odd moduli below the 2^31 limit, from the smallest one to 2^31 - 1.
static const uint64_t moduli[] = {3, 5, 97, 7681, 12289, 65537, 1073741827, 2147483647};
#define NB_MODULI (sizeof(moduli) / sizeof(moduli[0]))

static const uint64_t R_BITS = 32;

/** @brief Values to try modulo q: the edges of [0, q) and a few others. */
static uint64_t sample_value(uint64_t q, int i)
{
	switch (i)
	{
		case 0:
			return 0;
		case 1:
			return 1;
		case 2:
			return q - 1;
		case 3:
			return q / 2;
		default:
			return (UINT64_C(0x9e3779b97f4a7c15) * (uint64_t)i) % q;
	}
}
#define NB_SAMPLES 40

PVDA_TEST(montgomery, tild_is_minus_inverse_of_q)
{
	for (size_t i = 0; i < NB_MODULI; ++i)
	{
		uint64_t q      = moduli[i];
		uint64_t q_tild = pvdai_montgomery_get_tilde(q);
		PVDA_ASSERT(PVDA_LT(u64, q_tild, UINT64_C(1) << R_BITS));
		// q * q_tild = -1 mod 2^32
		PVDA_ASSERT_MSG(PVDA_EQ(u64, (q * q_tild) & 0xFFFFFFFFu, 0xFFFFFFFFu), "q = %" PRIu64, q);
	}
}

PVDA_TEST(montgomery, r2modq)
{
	for (size_t i = 0; i < NB_MODULI; ++i)
	{
		uint64_t q = moduli[i];
		// R^2 = 2^64 mod q
		uint64_t r2 = pvda_test_mulmod(UINT64_C(1) << 32, UINT64_C(1) << 32, q);
		PVDA_ASSERT_MSG(PVDA_EQ(u64, pvdai_montgomery_get_r2(q), r2), "q = %" PRIu64, q);
	}
}

PVDA_TEST(montgomery, red_is_division_by_R)
{
	for (size_t i = 0; i < NB_MODULI; ++i)
	{
		uint64_t q      = moduli[i];
		uint64_t q_tild = pvdai_montgomery_get_tilde(q);
		// Inputs in [0, q * R)
		const uint64_t inputs[] = {
		    0, 1, q - 1, q, (q << R_BITS) - 1, (q << R_BITS) / 3, UINT64_C(12345678901) % (q << R_BITS)};
		for (size_t j = 0; j < sizeof(inputs) / sizeof(inputs[0]); ++j)
		{
			uint64_t r = pvdai_montgomery_reduce(inputs[j], q, q_tild);
			PVDA_ASSERT_MSG(PVDA_LT(u64, r, q), "q = %" PRIu64 ", m = %" PRIu64, q, inputs[j]);
			// r * R = m mod q
			PVDA_ASSERT_MSG(PVDA_EQ(u64, pvda_test_mulmod(r, UINT64_C(1) << R_BITS, q), inputs[j] % q),
			                "q = %" PRIu64 ", m = %" PRIu64, q, inputs[j]);
		}
	}
}

PVDA_TEST(montgomery, encode_decode_round_trip)
{
	for (size_t i = 0; i < NB_MODULI; ++i)
	{
		uint64_t q      = moduli[i];
		uint64_t q_tild = pvdai_montgomery_get_tilde(q);
		uint64_t r2     = pvdai_montgomery_get_r2(q);
		for (int s = 0; s < NB_SAMPLES; ++s)
		{
			uint64_t x   = sample_value(q, s);
			uint64_t x_m = pvdai_montgomery_encode(x, q, q_tild, r2);
			PVDA_ASSERT(PVDA_LT(u64, x_m, q));
			// x_m = x * R mod q
			PVDA_ASSERT_MSG(PVDA_EQ(u64, x_m, pvda_test_mulmod(x, UINT64_C(1) << R_BITS, q)),
			                "q = %" PRIu64 ", x = %" PRIu64, q, x);
			PVDA_ASSERT_MSG(PVDA_EQ(u64, pvdai_montgomery_decode(x_m, q, q_tild), x), "q = %" PRIu64 ", x = %" PRIu64,
			                q, x);
		}
	}
}

PVDA_TEST(montgomery, mult_matches_modular_product)
{
	for (size_t i = 0; i < NB_MODULI; ++i)
	{
		uint64_t q      = moduli[i];
		uint64_t q_tild = pvdai_montgomery_get_tilde(q);
		uint64_t r2     = pvdai_montgomery_get_r2(q);
		for (int a = 0; a < NB_SAMPLES; ++a)
			for (int b = 0; b < 8; ++b)
			{
				uint64_t x = sample_value(q, a), y = sample_value(q, b);
				uint64_t p_m = pvdai_montgomery_mul(pvdai_montgomery_encode(x, q, q_tild, r2),
				                                    pvdai_montgomery_encode(y, q, q_tild, r2), q, q_tild);
				PVDA_ASSERT_MSG(PVDA_EQ(u64, pvdai_montgomery_decode(p_m, q, q_tild), (x * y) % q),
				                "q = %" PRIu64 ", %" PRIu64 " * %" PRIu64, q, x, y);
			}
	}
}

PVDA_TEST(montgomery, pow_exp)
{
	for (size_t i = 0; i < NB_MODULI; ++i)
	{
		uint64_t q      = moduli[i];
		uint64_t q_tild = pvdai_montgomery_get_tilde(q);
		uint64_t r2     = pvdai_montgomery_get_r2(q);
		uint64_t one_m  = pvdai_montgomery_encode(1, q, q_tild, r2);
		for (int s = 0; s < 10; ++s)
		{
			uint64_t x   = sample_value(q, s);
			uint64_t x_m = pvdai_montgomery_encode(x, q, q_tild, r2);

			// x^0 = 1 (also for x = 0), x^1 = x
			PVDA_ASSERT(PVDA_EQ(u64, pvdai_montgomery_decode(pvdai_montgomery_pow(x_m, 0, q, q_tild, one_m), q, q_tild),
			                    1 % q));
			PVDA_ASSERT(
			    PVDA_EQ(u64, pvdai_montgomery_decode(pvdai_montgomery_pow(x_m, 1, q, q_tild, one_m), q, q_tild), x));

			// Against naive exponentiation
			const uint64_t exps[] = {2, 3, 17, 1000, q - 1};
			for (size_t e = 0; e < sizeof(exps) / sizeof(exps[0]); ++e)
			{
				uint64_t expected = 1 % q;
				for (uint64_t b = x, n = exps[e]; n; n >>= 1, b = (b * b) % q)
					if (n & 1) expected = (expected * b) % q;
				uint64_t got = pvdai_montgomery_decode(pvdai_montgomery_pow(x_m, exps[e], q, q_tild, one_m), q, q_tild);
				PVDA_ASSERT_MSG(PVDA_EQ(u64, got, expected), "q = %" PRIu64 ", %" PRIu64 " ^ %" PRIu64, q, x, exps[e]);
			}
		}
	}
}

// base^exp mod m, for m < 2^32
static uint64_t pow_exp_mod(uint64_t base, uint64_t exp, uint64_t m)
{
	uint64_t ans  = 1 % m;
	uint64_t mult = base % m;
	while (exp > 0)
	{
		if (exp & 1) ans = (ans * mult) % m;
		exp  = exp / 2;
		mult = (mult * mult) % m;
	}
	return ans;
}

PVDA_TEST(montgomery, mul_random)
{
	uint64_t primes[] = {3, 5, 7, 13, 6701, 7793, 2147483647};

	for (size_t i = 0; i < sizeof(primes) / sizeof(primes[0]); ++i)
	{
		uint64_t pi     = primes[i];
		uint64_t p_tild = pvdai_montgomery_get_tilde(pi);
		uint64_t r2modp = pvdai_montgomery_get_r2(pi);

		for (size_t r = 0; r < 100; ++r)
		{
			uint64_t x = 1 + pvda_test_rand64() % (pi - 1);
			uint64_t y = 1 + pvda_test_rand64() % (pi - 1);

			uint64_t x_m, y_m;
			x_m = pvdai_montgomery_encode(x, pi, p_tild, r2modp);
			y_m = pvdai_montgomery_encode(y, pi, p_tild, r2modp);

			uint64_t xy_m        = pvdai_montgomery_mul(x_m, y_m, pi, p_tild);
			uint64_t xy_observed = pvdai_montgomery_decode(xy_m, pi, p_tild);

			uint64_t expc_val = (x * y) % pi;

			PVDA_ASSERT(PVDA_EQ(u64, xy_observed, expc_val));
		}
	}
}

PVDA_TEST(montgomery, pow_random)
{
	uint64_t primes[] = {3, 5, 7, 13, 6701, 7793, 2147483647};

	for (size_t i = 0; i < sizeof(primes) / sizeof(primes[0]); ++i)
	{
		uint64_t pi     = primes[i];
		uint64_t p_tild = pvdai_montgomery_get_tilde(pi);
		uint64_t r2modp = pvdai_montgomery_get_r2(pi);
		uint64_t one_m  = pvdai_montgomery_encode(1, pi, p_tild, r2modp);

		for (size_t r = 0; r < 100; ++r)
		{
			uint64_t x  = 1 + pvda_test_rand64() % (pi - 1);
			uint64_t ex = 1 + pvda_test_rand64() % (pi - 1);

			uint64_t x_m;
			x_m = pvdai_montgomery_encode(x, pi, p_tild, r2modp);

			uint64_t x_exp_m  = pvdai_montgomery_pow(x_m, ex, pi, p_tild, one_m);
			uint64_t obs_val  = pvdai_montgomery_decode(x_exp_m, pi, p_tild);
			uint64_t expc_val = pow_exp_mod(x, ex, pi);

			PVDA_ASSERT(PVDA_EQ(u64, obs_val, expc_val));
		}
	}
}
