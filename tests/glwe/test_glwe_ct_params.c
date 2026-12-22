#include <math.h>
#include <stdint.h>
#include <stdlib.h>

#include "pvda/common/status.h"
#include "pvda/glwe/params.h"
#include "pvda/poly/biv.h"
#include "pvda/poly/sample.h"
#include "pvda_test.h"
#include "test_utils.h"

// =============================================
// |                                           |
// |          Layout and derived sizes         |
// |                                           |
// =============================================

PVDA_TEST(glwe_params, l_a_l_b_and_sizes)
{
	// nb_limbs = k * l_a + l_b, with l_b = l_a (nb_limbs = 15) and l_b = l_a - 1 (nb_limbs = 14), k = 2
	PvdaGlweParams p;
	PVDA_ASSERT(PVDA_EQ(int, pvda_glwe_params_init(&p, 64, 2, 10, 15), PVDA_STATUS_OK));
	PVDA_ASSERT(PVDA_EQ(u64, p.nn, 64));
	PVDA_ASSERT(PVDA_EQ(u64, p.k, 2));
	PVDA_ASSERT(PVDA_EQ(u64, p.log2_base, 10));
	PVDA_ASSERT(PVDA_EQ(u64, p.nb_limbs, 15));
	PVDA_ASSERT(PVDA_EQ(u64, p.nb_limbs_mask, 5));
	PVDA_ASSERT(PVDA_EQ(u64, p.nb_limbs_body, 5));
	PVDA_ASSERT(PVDA_EQ(dbl, pvda_test_glwe_epsilon(&p), ldexp(1.0, -50)));

	PVDA_ASSERT(PVDA_EQ(int, pvda_glwe_params_init(&p, 64, 2, 10, 14), PVDA_STATUS_OK));
	PVDA_ASSERT(PVDA_EQ(u64, p.nb_limbs_mask, 5));
	PVDA_ASSERT(PVDA_EQ(u64, p.nb_limbs_body, 4));
	PVDA_ASSERT(PVDA_EQ(dbl, pvda_test_glwe_epsilon(&p), ldexp(1.0, -40)));

	// Smallest valid layout: one limb for every polynomial
	PVDA_ASSERT(PVDA_EQ(int, pvda_glwe_params_init(&p, 1, 1, 1, 2), PVDA_STATUS_OK));
	PVDA_ASSERT(PVDA_EQ(u64, p.nb_limbs_mask, 1));
	PVDA_ASSERT(PVDA_EQ(u64, p.nb_limbs_body, 1));

	// log2_base = 63 is the largest supported base
	PVDA_ASSERT(PVDA_EQ(int, pvda_glwe_params_init(&p, 64, 1, 63, 2), PVDA_STATUS_OK));
}

PVDA_TEST(glwe_params, rejects_invalid_parameters)
{
	PvdaGlweParams p            = pvda_test_glwe_params(64, 1, 10, 4);
	const PvdaGlweParams before = p;
	const int inv               = PVDA_STATUS_INVALID_ARGUMENT;
	PVDA_ASSERT(PVDA_EQ(int, pvda_glwe_params_init(&p, 0, 1, 10, 4), inv));            // nn = 0
	PVDA_ASSERT(PVDA_EQ(int, pvda_glwe_params_init(&p, 64, 0, 10, 4), inv));           // k = 0
	PVDA_ASSERT(PVDA_EQ(int, pvda_glwe_params_init(&p, 64, 1, 0, 4), inv));            // log2_base = 0
	PVDA_ASSERT(PVDA_EQ(int, pvda_glwe_params_init(&p, 64, 1, 64, 4), inv));           // log2_base > 63
	PVDA_ASSERT(PVDA_EQ(int, pvda_glwe_params_init(&p, 64, 1, 10, 0), inv));           // no limbs
	PVDA_ASSERT(PVDA_EQ(int, pvda_glwe_params_init(&p, 64, 2, 10, 13), inv));          // l_a = 4, l_b = 5
	PVDA_ASSERT(PVDA_EQ(int, pvda_glwe_params_init(&p, 64, 4, 10, 42), inv));          // l_a = 8, l_b = 10
	PVDA_ASSERT(PVDA_EQ(int, pvda_glwe_params_init(&p, 64, 1, 10, 1), inv));           // l_a = 1, empty body
	PVDA_ASSERT(PVDA_EQ(int, pvda_glwe_params_init(&p, 64, 3, 10, 3), inv));           // l_a = 1, empty body
	PVDA_ASSERT(PVDA_EQ(int, pvda_glwe_params_init(&p, 64, UINT64_MAX, 10, 4), inv));  // k + 1 overflows
	// A failed init leaves the parameters unchanged
	PVDA_ASSERT(pvda_glwe_params_is_equal(&p, &before));
}

PVDA_TEST(glwe_params, is_equal_compares_every_field)
{
	const PvdaGlweParams a = pvda_test_glwe_params(64, 2, 10, 15);
	PVDA_ASSERT(pvda_glwe_params_is_equal(&a, &a));
	PvdaGlweParams b = pvda_test_glwe_params(128, 2, 10, 15);
	PVDA_ASSERT(!pvda_glwe_params_is_equal(&a, &b));
	b = pvda_test_glwe_params(64, 1, 10, 10);
	PVDA_ASSERT(!pvda_glwe_params_is_equal(&a, &b));
	b = pvda_test_glwe_params(64, 2, 11, 15);
	PVDA_ASSERT(!pvda_glwe_params_is_equal(&a, &b));
	b = pvda_test_glwe_params(64, 2, 10, 14);
	PVDA_ASSERT(!pvda_glwe_params_is_equal(&a, &b));
}

// =============================================
// |                                           |
// |            Noise of each type             |
// |                                           |
// =============================================

// log2_base * nb_limbs = 40: sigma = 2^-30 is 2^10 on the last limb
#define NOISE_PRECISION 40

PVDA_TEST(noise, sigma_must_fit_on_the_last_limb)
{
	PvdaNoise e = {PVDA_NOISE_NORMAL, ldexp(1.0, -41)};  // < 1 on the last limb
	PVDA_ASSERT(isnan(pvda_noise_get_stdev(&e, NOISE_PRECISION)));
	e.sigma = ldexp(1.0, 24);  // > 2^63 on the last limb
	PVDA_ASSERT(isnan(pvda_noise_get_stdev(&e, NOISE_PRECISION)));
	// sqrt(3) * sigma, the bound of the uniform noise, exceeds 2^63 on the last limb before sigma does
	const PvdaNoise wide = {PVDA_NOISE_UNIFORM, ldexp(1.0, 23)};
	PVDA_ASSERT(isnan(pvda_noise_get_stdev(&wide, NOISE_PRECISION)));
	e.sigma = ldexp(1.0, -40);  // exactly 1
	PVDA_ASSERT(PVDA_EQ(dbl, pvda_noise_get_stdev(&e, NOISE_PRECISION), ldexp(1.0, -40)));
	e.sigma = -1.0;
	PVDA_ASSERT(isnan(pvda_noise_get_stdev(&e, NOISE_PRECISION)));
	e.sigma = NAN;
	PVDA_ASSERT(isnan(pvda_noise_get_stdev(&e, NOISE_PRECISION)));
	e.sigma = INFINITY;
	PVDA_ASSERT(isnan(pvda_noise_get_stdev(&e, NOISE_PRECISION)));
	e = (PvdaNoise){(PvdaNoiseType)42, ldexp(1.0, -30)};  // unknown noise type
	PVDA_ASSERT(isnan(pvda_noise_get_stdev(&e, NOISE_PRECISION)));
	e = (PvdaNoise){PVDA_NOISE_NORMAL, 0};  // no noise
	PVDA_ASSERT(PVDA_EQ(dbl, pvda_noise_get_stdev(&e, NOISE_PRECISION), 0));
}

PVDA_TEST(noise, stdev_of_each_type)
{
	PvdaNoise e = {PVDA_NOISE_UNIFORM_POW2, ldexp(1.0, -30)};
	PVDA_ASSERT(isnan(pvda_noise_get_stdev(&e, NOISE_PRECISION)));

	e.type   = PVDA_NOISE_UNIFORM;
	double b = (double)llround(sqrt(3.0) * 1024);
	PVDA_ASSERT(PVDA_EQ(dbl, pvda_noise_get_stdev(&e, NOISE_PRECISION), ldexp(sqrt(b * (b + 1) / 3), -40)));
	PVDA_ASSERT(fabs(pvda_noise_get_stdev(&e, NOISE_PRECISION) / ldexp(1.0, -30) - 1) < 1e-3);

	// n = 4 sigma^2 = 2^22 trials, stdev sqrt(n) / 2 = 2^10 exactly
	e.type = PVDA_NOISE_BINOMIAL;
	PVDA_ASSERT(PVDA_EQ(dbl, pvda_noise_get_stdev(&e, NOISE_PRECISION), ldexp(1.0, -30)));
	// n is rounded up to an even number: 4 sigma^2 = 9 -> 10
	e.sigma = ldexp(1.5, -40);
	PVDA_ASSERT(PVDA_EQ(dbl, pvda_noise_get_stdev(&e, NOISE_PRECISION), ldexp(0.5 * sqrt(10.0), -40)));
	// 2^30 trials is the limit
	e.sigma = ldexp(1.0, -26);
	PVDA_ASSERT(!isnan(pvda_noise_get_stdev(&e, NOISE_PRECISION)));
	e.sigma = ldexp(1.0, -25);
	PVDA_ASSERT(isnan(pvda_noise_get_stdev(&e, NOISE_PRECISION)));

	// The normal stdev is on the torus scale, not rescaled to the last limb
	e = (PvdaNoise){PVDA_NOISE_NORMAL, ldexp(1.0, -30)};
	PVDA_ASSERT(PVDA_EQ(dbl, pvda_noise_get_stdev(&e, NOISE_PRECISION), ldexp(1.0, -30)));
}

PVDA_TEST(noise, sample_fills_the_last_limb_only)
{
	PvdaBackend* module = pvda_test_backend(64);
	PvdaBiv* x          = pvda_biv_new(module, 4, 10);
	PVDA_ASSERT(x != NULL);

	// sigma = 2^-30 is 2^10 on the last limb, so ceil(log2(sqrt(3) * 2^10)) = 11 bits
	const PvdaNoise e = {PVDA_NOISE_UNIFORM_POW2, ldexp(1.0, -30)};
	PVDA_ASSERT(PVDA_EQ(int, pvda_biv_sample_noise(module, pvda_test_rng(), &x->v, &e), PVDA_STATUS_OK));
	int nonzero          = 0;
	const int64_t* coefs = pvda_test_biv_coefs(&x->v);
	for (uint64_t i = 0; i < 3 * 64; ++i) PVDA_ASSERT(PVDA_EQ(i64, coefs[i], 0));
	for (uint64_t i = 3 * 64; i < 4 * 64; ++i)
	{
		PVDA_ASSERT(coefs[i] >= -1024 && coefs[i] < 1024);
		nonzero += coefs[i] != 0;
	}
	PVDA_ASSERT(nonzero > 0);

	// Invalid noise is rejected
	const PvdaNoise bad = {PVDA_NOISE_NORMAL, ldexp(1.0, -41)};
	PVDA_ASSERT(
	    PVDA_EQ(int, pvda_biv_sample_noise(module, pvda_test_rng(), &x->v, &bad), PVDA_STATUS_INVALID_ARGUMENT));

	pvda_biv_free(x);
	pvda_backend_free(module);
}
