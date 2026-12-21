#include <float.h>
#include <stdint.h>

#include "adapter/backend_internal.h"
#include "common/math_internal.h"
#include "montgomery_private.h"
#include "pvda/adapter/backend.h"
#include "pvda/adapter/rng.h"
#include "pvda_test.h"
#include "test_utils.h"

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

PVDA_TEST(heint_helpers, inverse_via_euclid)
{
	PvdaBackend* module = pvda_test_backend(4);
	uint64_t primes[]   = {3, 5, 7, 13, 6701, 7793, 2147483647};

	for (size_t i = 0; i < sizeof(primes) / sizeof(primes[0]); ++i)
	{
		uint64_t pi = primes[i];
		for (size_t r = 0; r < 100; ++r)
		{
			uint64_t x;
			pvda_rng_sample_uniform(pvdai_backend_get_rng(module), (int64_t*)(&x), 1, 1, pi - 1);

			uint64_t x_inv = pvdai_i64_invert_mod(x, pi);
			uint64_t prd   = (x * x_inv) % pi;

			PVDA_ASSERT(PVDA_EQ(u64, prd, 1));
		}
	}

	pvda_backend_free(module);
}

PVDA_TEST(heint_helpers, mont_mult)
{
	PvdaBackend* module = pvda_test_backend(4);
	uint64_t primes[]   = {3, 5, 7, 13, 6701, 7793, 2147483647};

	for (size_t i = 0; i < sizeof(primes) / sizeof(primes[0]); ++i)
	{
		uint64_t pi     = primes[i];
		uint64_t p_tild = pvdai_montgomery_get_tilde(pi);
		uint64_t r2modp = pvdai_montgomery_get_r2(pi);

		for (size_t r = 0; r < 100; ++r)
		{
			uint64_t x, y;
			pvda_rng_sample_uniform(pvdai_backend_get_rng(module), (int64_t*)(&x), 1, 1, pi - 1);
			pvda_rng_sample_uniform(pvdai_backend_get_rng(module), (int64_t*)(&y), 1, 1, pi - 1);

			uint64_t x_m, y_m;
			x_m = pvdai_montgomery_encode(x, pi, p_tild, r2modp);
			y_m = pvdai_montgomery_encode(y, pi, p_tild, r2modp);

			uint64_t xy_m        = pvdai_montgomery_mul(x_m, y_m, pi, p_tild);
			uint64_t xy_observed = pvdai_montgomery_decode(xy_m, pi, p_tild);

			uint64_t expc_val = (x * y) % pi;

			PVDA_ASSERT(PVDA_EQ(u64, xy_observed, expc_val));
		}
	}

	pvda_backend_free(module);
}

PVDA_TEST(heint_helpers, mont_pow)
{
	PvdaBackend* module = pvda_test_backend(4);
	uint64_t primes[]   = {3, 5, 7, 13, 6701, 7793, 2147483647};

	for (size_t i = 0; i < sizeof(primes) / sizeof(primes[0]); ++i)
	{
		uint64_t pi     = primes[i];
		uint64_t p_tild = pvdai_montgomery_get_tilde(pi);
		uint64_t r2modp = pvdai_montgomery_get_r2(pi);
		uint64_t one_m  = pvdai_montgomery_encode(1, pi, p_tild, r2modp);

		for (size_t r = 0; r < 100; ++r)
		{
			uint64_t x, ex;
			pvda_rng_sample_uniform(pvdai_backend_get_rng(module), (int64_t*)(&x), 1, 1, pi - 1);
			pvda_rng_sample_uniform(pvdai_backend_get_rng(module), (int64_t*)(&ex), 1, 1, pi - 1);

			uint64_t x_m;
			x_m = pvdai_montgomery_encode(x, pi, p_tild, r2modp);

			uint64_t x_exp_m  = pvdai_montgomery_pow(x_m, ex, pi, p_tild, one_m);
			uint64_t obs_val  = pvdai_montgomery_decode(x_exp_m, pi, p_tild);
			uint64_t expc_val = pow_exp_mod(x, ex, pi);

			PVDA_ASSERT(PVDA_EQ(u64, obs_val, expc_val));
		}
	}

	pvda_backend_free(module);
}
