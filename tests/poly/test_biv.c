#include <float.h>
#include <inttypes.h>
#include <math.h>
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#include "adapter/backend_internal.h"
#include "common/math_internal.h"
#include "pvda/common/status.h"
#include "pvda/glwe/params.h"
#include "pvda/poly/biv.h"
#include "pvda/poly/sample.h"
#include "pvda/poly/univ.h"
#include "pvda_test.h"
#include "test_utils.h"

#define ASSERT_OK(call) PVDA_ASSERT(PVDA_EQ(int, (call), 0))

//! COMMON PART (begin)

PVDA_TEST_P(biv_to_rnx, runs, PvdaTstParams, default_params_fn)
{
	INIT_PVDA_PARAMS_GLWE(param);

	PvdaBiv* pol               = pvda_biv_new(module, params_glwe->nb_limbs_mask, params_glwe->log2_base);
	PvdaRnx* pol_univ_computed = pvda_rnx_new(params_glwe->nn);

	//Set the first limb for the first coefficient to 1, ie, first coefficient is set to 2^-kappa
	pvda_test_biv_set(&pol->v, 0, 0, 1);

	ASSERT_OK(pvda_biv_to_rnx(module, pol_univ_computed, &pol->v, 0));

	//Checks that the first coefficient is indeed 2^-kappa
	PVDA_ASSERT(PVDA_EQ(dbl, pol_univ_computed->ptr[0], ldexp(1.0, -(int)params_glwe->log2_base)));

	//And the rest should be 0
	for (uint64_t p = 1; p < params_glwe->nn; p++)
		PVDA_ASSERT_MSG(PVDA_EQ(dbl, pol_univ_computed->ptr[p], 0), "pol_univ_computed[%" PRIu64 "] = %g ", p,
		                pol_univ_computed->ptr[p]);

	pvda_biv_free(pol);
	pvda_rnx_free(pol_univ_computed);

	DELETE_PVDA_PARAMS_GLWE;
}

PVDA_TEST_P(rnx_to_biv, one_test, PvdaTstParams, default_params_fn)
{
	INIT_PVDA_PARAMS_GLWE(param);

	PvdaRnx* pol_univ     = pvda_rnx_new(params_glwe->nn);
	PvdaBiv* pol_computed = pvda_biv_new(module, params_glwe->nb_limbs_mask, params_glwe->log2_base);

	pvda_rnx_zero(pol_univ);
	// Define pol_univ(X) = 2^{-params->kappa} , i.e. in Zn[X,Y] pol(X,Y) = Y
	pol_univ->ptr[0] = ldexp(1.0, -(int)params_glwe->log2_base);

	// Compute pol_univ's base-2params->kappa normalized decomposition
	ASSERT_OK(pvda_rnx_to_biv(module, &pol_computed->v, pol_univ, 0));

	// Asserts pol_computed = Y
	const int64_t* coefs = pvda_test_biv_coefs(&pol_computed->v);
	PVDA_ASSERT(PVDA_EQ(i64, coefs[0], 1));
	for (uint64_t i = 1; i < params_glwe->nb_limbs_mask * params_glwe->nn; i++)
		PVDA_ASSERT_MSG(PVDA_EQ(i64, coefs[i], 0), "limb %" PRIu64 ", coefficient %" PRIu64, i / params_glwe->nn,
		                i % params_glwe->nn);

	pvda_rnx_free(pol_univ);
	pvda_biv_free(pol_computed);

	DELETE_PVDA_PARAMS_GLWE;
}

PVDA_TEST_P(rnx_to_biv, basic, PvdaTstParams, default_params_fn)
{
	INIT_PVDA_PARAMS_GLWE(param);

	PvdaRnx* pol_univ     = pvda_rnx_new(params_glwe->nn);
	PvdaBiv* pol_computed = pvda_biv_new(module, params_glwe->nb_limbs_mask, params_glwe->log2_base);

	// Draws normaly pol_univ in Rn[X] (!= torus)
	rnx_random_vec(pol_univ, params_glwe);

	// Computes pol_univ's base-2params->kappa normalized decomposition
	ASSERT_OK(pvda_rnx_to_biv(module, &pol_computed->v, pol_univ, 0));

	double err_length = pvda_test_glwe_epsilon(params_glwe) + 3 * DBL_EPSILON;

	const int64_t* coefs = pvda_test_biv_coefs(&pol_computed->v);

	// Asserts pol_computed, in Rn[X] (with Y = 2^{-params->kappa}), is equal to pol_univ
	for (uint64_t p = 0; p < params_glwe->nn; p++)
	{
		double pol_computed_p = 0;
		for (uint64_t i = 1; i <= params_glwe->nb_limbs_mask; i++)
			pol_computed_p += ldexp((double)coefs[(i - 1) * params_glwe->nn + p], -(int)(i * params_glwe->log2_base));

		PVDA_ASSERT(PVDA_NEAR(pvdai_rnx_get_torus_distance(pol_computed_p, pol_univ->ptr[p]), 0, err_length));
	}

	pvda_rnx_free(pol_univ);
	pvda_biv_free(pol_computed);

	DELETE_PVDA_PARAMS_GLWE;
}

// pvda_rnx_to_biv must overwrite every limb of the output, whatever the buffer held before.
// Converts the same input into a zeroed buffer and into a garbage-filled buffer: both results must be identical.
// The input sweeps powers of two from 2^-1 down to 2^-(kappa * l_a), so that small values (which have fewer
// significant limbs than the depth allows) are covered.
PVDA_TEST_P(rnx_to_biv, overwrites_reused_buffer, PvdaTstParams, default_params_fn)
{
	INIT_PVDA_PARAMS_GLWE(param);

	uint64_t nn       = params_glwe->nn;
	uint64_t l_a      = params_glwe->nb_limbs_mask;
	uint64_t max_bits = params_glwe->log2_base * l_a;

	PvdaRnx* pol_univ    = pvda_rnx_new(nn);
	PvdaBiv* pol_zeroed  = pvda_biv_new(module, l_a, params_glwe->log2_base);
	PvdaBiv* pol_garbage = pvda_biv_new(module, l_a, params_glwe->log2_base);

	for (uint64_t p = 0; p < nn; p++)
	{
		double sign      = (p & 1) ? -1.0 : 1.0;
		pol_univ->ptr[p] = sign * ldexp(1.0, -(int)(1 + p % max_bits));
	}

	pvda_test_biv_fill(&pol_garbage->v, 12345);

	ASSERT_OK(pvda_rnx_to_biv(module, &pol_zeroed->v, pol_univ, 0));
	ASSERT_OK(pvda_rnx_to_biv(module, &pol_garbage->v, pol_univ, 0));

	const int64_t* garbage = pvda_test_biv_coefs(&pol_garbage->v);
	const int64_t* zeroed  = pvda_test_biv_coefs(&pol_zeroed->v);
	for (uint64_t i = 0; i < l_a * nn; i++)
		PVDA_ASSERT_MSG(PVDA_EQ(i64, garbage[i], zeroed[i]), "limb %" PRIu64 ", coefficient %" PRIu64, i / nn, i % nn);

	pvda_rnx_free(pol_univ);
	pvda_biv_free(pol_zeroed);
	pvda_biv_free(pol_garbage);

	DELETE_PVDA_PARAMS_GLWE;
}

PVDA_TEST_P(rnx_to_biv, maths_test, PvdaTstParams, default_params_fn)
{
	INIT_PVDA_PARAMS_GLWE(param);

	PvdaRnx* pol_univ          = pvda_rnx_new(params_glwe->nn);
	PvdaBiv* pol_computed      = pvda_biv_new(module, params_glwe->nb_limbs_mask, params_glwe->log2_base);
	PvdaRnx* pol_univ_computed = pvda_rnx_new(params_glwe->nn);

	rnx_random_vec(pol_univ, params_glwe);

	ASSERT_OK(pvda_rnx_to_biv(module, &pol_computed->v, pol_univ, 0));

	ASSERT_OK(pvda_biv_to_rnx(module, pol_univ_computed, &pol_computed->v, 0));

	double err_length = params_glwe->nb_limbs_mask + 3 * DBL_EPSILON;

	// Asserts pol_univ_computed(X) = pol_univ(X)
	for (uint64_t p = 0; p < params_glwe->nn; p++)
	{
		PVDA_ASSERT(
		    PVDA_NEAR(pvdai_rnx_get_torus_distance(pol_univ->ptr[p], pol_univ_computed->ptr[p]), 0, err_length));
	}

	pvda_rnx_free(pol_univ);
	pvda_biv_free(pol_computed);
	pvda_rnx_free(pol_univ_computed);

	DELETE_PVDA_PARAMS_GLWE;
}

/** @brief Fills a with uniformly random 64-bit torus coefficients. */
static void tnx_random_full(PvdaTnx* a)
{
	ASSERT_OK(pvda_znx_sample_uniform_pow2(pvda_test_rng(), &(PvdaZnx){.nn = a->nn, .ptr = (int64_t*)a->ptr}, 64));
}

PVDA_TEST_P(tnx_to_biv, maths_test, PvdaTstParams, default_params_fn)
{
	INIT_PVDA_PARAMS_GLWE(param);

	PvdaTnx* pol_univ          = pvda_tnx_new(params_glwe->nn);
	PvdaBiv* pol_computed      = pvda_biv_new(module, params_glwe->nb_limbs_mask, params_glwe->log2_base);
	PvdaTnx* pol_univ_computed = pvda_tnx_new(params_glwe->nn);

	tnx_random_full(pol_univ);

	ASSERT_OK(pvda_tnx_to_biv(module, &pol_computed->v, pol_univ, 0));

	ASSERT_OK(pvda_biv_to_tnx(module, pol_univ_computed, &pol_computed->v, 0));

	uint64_t bits = params_glwe->nb_limbs_mask * params_glwe->log2_base;
	assert_tnx_close_enough_vec(pol_univ->ptr, pol_univ_computed->ptr, params_glwe->nn, bits);

	pvda_tnx_free(pol_univ);
	pvda_biv_free(pol_computed);
	pvda_tnx_free(pol_univ_computed);

	DELETE_PVDA_PARAMS_GLWE;
}

PVDA_TEST_P(tnx_rnx_to_biv, maths_test, PvdaTstParams, default_params_fn)
{
	INIT_PVDA_PARAMS_GLWE(param);

	PvdaTnx* pol_univ          = pvda_tnx_new(params_glwe->nn);
	PvdaBiv* pol_computed      = pvda_biv_new(module, params_glwe->nb_limbs_mask, params_glwe->log2_base);
	PvdaTnx* pol_univ_computed = pvda_tnx_new(params_glwe->nn);

	tnx_random_full(pol_univ);

	ASSERT_OK(pvda_tnx_to_biv(module, &pol_computed->v, pol_univ, 0));

	ASSERT_OK(pvda_biv_to_tnx(module, pol_univ_computed, &pol_computed->v, 0));

	uint64_t bits = params_glwe->nb_limbs_mask * params_glwe->log2_base;
	assert_tnx_close_enough_vec(pol_univ->ptr, pol_univ_computed->ptr, params_glwe->nn, bits);

	pvda_tnx_free(pol_univ);
	pvda_biv_free(pol_computed);
	pvda_tnx_free(pol_univ_computed);

	DELETE_PVDA_PARAMS_GLWE;
}

PVDA_TEST_P(tnx_to_biv, small_znx, PvdaTstParams, default_params_fn)
{
	INIT_PVDA_PARAMS_GLWE(param);

	PvdaTnx* pol_univ          = pvda_tnx_new(params_glwe->nn);
	PvdaBiv* pol_computed      = pvda_biv_new(module, params_glwe->nb_limbs_mask, params_glwe->log2_base);
	PvdaTnx* pol_univ_computed = pvda_tnx_new(params_glwe->nn);

	tnx_random_full(pol_univ);

	ASSERT_OK(pvda_tnx_to_biv(module, &pol_computed->v, pol_univ, 0));

	ASSERT_OK(pvda_biv_to_tnx(module, pol_univ_computed, &pol_computed->v, 0));

	uint64_t bits = params_glwe->nb_limbs_mask * params_glwe->log2_base;
	assert_tnx_close_enough_vec(pol_univ->ptr, pol_univ_computed->ptr, params_glwe->nn, bits);

	pvda_tnx_free(pol_univ);
	pvda_biv_free(pol_computed);
	pvda_tnx_free(pol_univ_computed);

	DELETE_PVDA_PARAMS_GLWE;
}

PVDA_TEST_P(tnx_rnx_encoding, back_and_forth_tnx_via_biv, PvdaTstParams, default_params_fn)
{
	INIT_PVDA_PARAMS_GLWE(param);
	uint64_t vec_size = params_glwe->nn;

	PvdaRnx* rnx_values = pvda_rnx_new(params_glwe->nn);
	PvdaTnx* tnx_values = pvda_tnx_new(params_glwe->nn);
	PvdaTnx* tnx_final  = pvda_tnx_new(params_glwe->nn);
	PvdaBiv* biv        = pvda_biv_new(module, params_glwe->nb_limbs_mask, params_glwe->log2_base);

	uint64_t l     = params_glwe->nb_limbs_mask;
	uint64_t kappa = params_glwe->log2_base;
	// Max precision according to biv representation
	uint64_t precisionk = l * kappa;

	// Max precision is limited by float precision
	uint64_t precision = precisionk > 53 ? 53 : precisionk;

	tnx_random_full(tnx_values);

	ASSERT_OK(pvda_tnx_to_biv(module, &biv->v, tnx_values, 0));
	ASSERT_OK(pvda_biv_to_rnx(module, rnx_values, &biv->v, 0));
	ASSERT_OK(pvda_rnx_to_tnx(tnx_final, rnx_values));

	assert_tnx_close_enough_vec(tnx_final->ptr, tnx_values->ptr, vec_size, precision);

	pvda_rnx_free(rnx_values);
	pvda_tnx_free(tnx_values);
	pvda_tnx_free(tnx_final);
	pvda_biv_free(biv);

	DELETE_PVDA_PARAMS_GLWE;
}

PVDA_TEST_P(tnx_rnx_encoding, back_and_forth_tnx_via_biv_minus_offset, PvdaTstParams, default_params_fn)
{
	INIT_PVDA_PARAMS_GLWE(param);
	uint64_t vec_size = params_glwe->nn;

	PvdaRnx* rnx_values = pvda_rnx_new(params_glwe->nn);
	PvdaTnx* tnx_values = pvda_tnx_new(params_glwe->nn);
	PvdaTnx* tnx_final  = pvda_tnx_new(params_glwe->nn);
	PvdaBiv* biv        = pvda_biv_new(module, params_glwe->nb_limbs_mask, params_glwe->log2_base);

	for (int i = -5; i < 5; ++i)
	{
		uint64_t l     = params_glwe->nb_limbs_mask;
		uint64_t kappa = params_glwe->log2_base;

		// Max precision according to biv representation
		uint64_t precisionk = l * kappa;
		if (i > 0) precisionk -= (uint64_t)i;

		// Max precision is limited by float precision
		uint64_t precision = precisionk >= 53 ? 53 : precisionk;

		ASSERT_OK(pvda_znx_sample_uniform_pow2(pvda_test_rng(),
		                                       &(PvdaZnx){.nn = vec_size, .ptr = (int64_t*)tnx_values->ptr}, 56));

		ASSERT_OK(pvda_tnx_to_biv(module, &biv->v, tnx_values, i));
		ASSERT_OK(pvda_biv_to_rnx(module, rnx_values, &biv->v, i));
		ASSERT_OK(pvda_rnx_to_tnx(tnx_final, rnx_values));

		assert_tnx_close_enough_vec(tnx_final->ptr, tnx_values->ptr, vec_size, precision);
	}

	pvda_rnx_free(rnx_values);
	pvda_tnx_free(tnx_values);
	pvda_tnx_free(tnx_final);
	pvda_biv_free(biv);

	DELETE_PVDA_PARAMS_GLWE;
}

PVDA_TEST_P(tnx_rnx_encoding, back_and_forth_rnx_via_biv, PvdaTstParams, default_params_fn)
{
	INIT_PVDA_PARAMS_GLWE(param);
	uint64_t vec_size = params_glwe->nn;

	double biv_err = pvda_test_glwe_epsilon(params_glwe);

	PvdaRnx* rnx_values = pvda_rnx_new(params_glwe->nn);
	PvdaTnx* tnx_values = pvda_tnx_new(params_glwe->nn);
	PvdaRnx* rnx_final  = pvda_rnx_new(params_glwe->nn);
	PvdaBiv* biv        = pvda_biv_new(module, params_glwe->nb_limbs_mask, params_glwe->log2_base);

	rnx_random_vec(rnx_values, params_glwe);
	for (uint64_t i = 0; i < vec_size; ++i)
	{
		rnx_values->ptr[i] = rnx_values->ptr[i] - floor(rnx_values->ptr[i]);
	}

	for (int i = 0; i < 5; ++i)
	{
		ASSERT_OK(pvda_rnx_to_biv(module, &biv->v, rnx_values, i));
		ASSERT_OK(pvda_biv_to_tnx(module, tnx_values, &biv->v, i));
		ASSERT_OK(pvda_tnx_to_rnx(rnx_final, tnx_values));

		double adj_biv_err = biv_err * (1 << i);

		pvda_assert_polynomial_distance(params_glwe, rnx_final, rnx_values, 3 * DBL_EPSILON + adj_biv_err,
		                                5 * DBL_EPSILON + adj_biv_err);
	}

	pvda_biv_free(biv);
	pvda_rnx_free(rnx_values);
	pvda_tnx_free(tnx_values);
	pvda_rnx_free(rnx_final);

	DELETE_PVDA_PARAMS_GLWE;
}

//! BIV POLY PART (begin)

/**
 * @brief Test pvda_biv_add correctness with random uniform polynomials
 */
PVDA_TEST_P(biv_add, basic, PvdaTstParams, default_params_fn)
{
	INIT_PVDA_PARAMS_GLWE(param);

	PvdaBiv* pol_lhs      = pvda_biv_new(module, params_glwe->nb_limbs_mask, params_glwe->log2_base);
	PvdaBiv* pol_rhs      = pvda_biv_new(module, params_glwe->nb_limbs_mask, params_glwe->log2_base);
	PvdaBiv* sum_observed = pvda_biv_new(module, params_glwe->nb_limbs_mask, params_glwe->log2_base);

	ASSERT_OK(pvda_biv_sample_uniform(module, pvda_test_rng(), &pol_lhs->v));
	ASSERT_OK(pvda_biv_sample_uniform(module, pvda_test_rng(), &pol_rhs->v));

	ASSERT_OK(pvda_biv_add(module, &sum_observed->v, &pol_lhs->v, &pol_rhs->v));

	// Asserts sum_computed = pol_lhs + pol_rhs
	const int64_t* sum = pvda_test_biv_coefs(&sum_observed->v);
	const int64_t* lhs = pvda_test_biv_coefs(&pol_lhs->v);
	const int64_t* rhs = pvda_test_biv_coefs(&pol_rhs->v);
	for (uint64_t i = 0; i < params_glwe->nb_limbs_mask * params_glwe->nn; i++)
		PVDA_ASSERT(PVDA_EQ(i64, sum[i], lhs[i] + rhs[i]));

	pvda_biv_free(pol_lhs);
	pvda_biv_free(pol_rhs);
	pvda_biv_free(sum_observed);

	DELETE_PVDA_PARAMS_GLWE;
}

// =============================================
// |                                           |
// |     Small fixed parameters (N = 64)       |
// |                                           |
// =============================================

// K = 12, l_a = 4 (48 bits of precision), l_b = 3
#define SN 64
#define SK 12

static PvdaGlweParams small_params(void) { return pvda_test_glwe_params(SN, 1, SK, 7); }

/** @brief A backend with a seeded RNG, so that the tests below are reproducible. */
static PvdaBackend* small_module(void)
{
	PvdaBackend* module = pvda_test_backend(SN);
	PvdaSeed seed;
	for (int i = 0; i < PVDA_SEED_BYTES; ++i) seed.bytes[i] = (uint8_t)(i * 7 + 2);
	pvda_test_set_rng(PVDA_RNG_CPU, &seed);
	return module;
}

static void assert_digits_in(const PvdaBivView* pol, int64_t lo, int64_t hi)
{
	const int64_t* coefs = pvda_test_biv_coefs(pol);
	for (uint64_t l = 0; l < pol->nb_limbs; ++l)
		for (uint64_t p = 0; p < pol->nn; ++p)
		{
			int64_t d = coefs[l * pol->nn + p];
			PVDA_ASSERT_MSG(d >= lo && d <= hi,
			                "limb %" PRIu64 " coef %" PRIu64 ": %" PRId64 " not in [%" PRId64 ", %" PRId64 "]", l, p, d,
			                lo, hi);
		}
}

// =============================================
// |                                           |
// |           Allocation and views            |
// |                                           |
// =============================================

PVDA_TEST(biv_alloc, new_biv_and_custom_params)
{
	PvdaBackend* module               = small_module();
	PvdaBackend* module32             = pvda_test_backend(32);
	const PvdaGlweParams params_val   = small_params();
	const PvdaGlweParams* params_glwe = &params_val;
	uint64_t l_a                      = params_glwe->nb_limbs_mask;
	PvdaBiv* a                        = pvda_biv_new(module, l_a, SK);
	PVDA_ASSERT((a) != NULL);
	PVDA_ASSERT(PVDA_EQ(ptr, a->v.backend, module));
	PVDA_ASSERT(PVDA_EQ(u64, a->v.nn, SN));
	PVDA_ASSERT(PVDA_EQ(u64, a->v.nb_limbs, l_a));
	PVDA_ASSERT(PVDA_EQ(u64, a->v.log2_base, SK));
	PVDA_ASSERT(PVDA_EQ(i64, a->v.stride, SN));
	const int64_t* a_coefs = pvda_test_biv_coefs(&a->v);
	for (uint64_t i = 0; i < l_a * SN; ++i) PVDA_ASSERT(PVDA_EQ(i64, a_coefs[i], 0));

	PvdaBiv* b = pvda_biv_new(module32, 9, SK);
	PVDA_ASSERT((b) != NULL);
	PVDA_ASSERT(PVDA_EQ(u64, b->v.nn, 32));
	PVDA_ASSERT(PVDA_EQ(u64, b->v.nb_limbs, 9));
	PVDA_ASSERT(PVDA_EQ(i64, b->v.stride, 32));
	const int64_t* b_coefs = pvda_test_biv_coefs(&b->v);
	for (uint64_t i = 0; i < 32 * 9; ++i) PVDA_ASSERT(PVDA_EQ(i64, b_coefs[i], 0));

	pvda_biv_free(a);
	pvda_biv_free(b);
	pvda_biv_free(NULL);
	pvda_backend_free(module32);
	pvda_backend_free(module);
}

PVDA_TEST(biv_alloc, view_does_not_copy)
{
	int64_t buf[3 * 10] = {0};
	PvdaBivView v       = {.backend = NULL, .nn = 8, .nb_limbs = 3, .log2_base = SK, .stride = 10, .ptr = buf};
	PVDA_ASSERT(PVDA_EQ(u64, v.nn, 8));
	PVDA_ASSERT(PVDA_EQ(u64, v.nb_limbs, 3));
	PVDA_ASSERT(PVDA_EQ(i64, v.stride, 10));
	PVDA_ASSERT(PVDA_EQ(ptr, v.ptr, buf));
	v.ptr[2 * v.stride + 7] = 5;
	PVDA_ASSERT(PVDA_EQ(i64, buf[27], 5));
}

// =============================================
// |                                           |
// |                Operations                 |
// |                                           |
// =============================================

PVDA_TEST(biv_ops, add_sub_including_missing_limbs_and_strides)
{
	PvdaBackend* module = small_module();
	PvdaRng* rng        = pvda_test_rng();
	PvdaBiv* ba         = pvda_biv_new(module, 4, SK);
	PvdaBiv* bb         = pvda_biv_new(module, 2, SK);
	PvdaBiv* br         = pvda_biv_new(module, 8, SK);
	PVDA_ASSERT(ba && bb && br);
	ASSERT_OK(pvda_biv_sample_uniform_pow2(module, rng, &ba->v, 40));
	ASSERT_OK(pvda_biv_sample_uniform_pow2(module, rng, &bb->v, 40));
	const int64_t* a = pvda_test_biv_coefs(&ba->v);
	const int64_t* b = pvda_test_biv_coefs(&bb->v);
	// Strided result: the odd limbs must not be touched
	pvda_test_biv_fill(&br->v, 99);
	PvdaBivView vr = pvda_test_biv_get_even_limbs(br);

	PVDA_ASSERT(PVDA_EQ(int, pvda_biv_add(module, &vr, &ba->v, &bb->v), 0));
	const int64_t* res = pvda_test_biv_coefs(&br->v);
	for (int l = 0; l < 4; ++l)
		for (int p = 0; p < SN; ++p)
		{
			int64_t expected = a[l * SN + p] + (l < 2 ? b[l * SN + p] : 0);
			PVDA_ASSERT(PVDA_EQ(i64, res[l * 2 * SN + p], expected));
			PVDA_ASSERT(PVDA_EQ(i64, res[l * 2 * SN + SN + p], 99));
		}

	PVDA_ASSERT(PVDA_EQ(int, pvda_biv_sub(module, &vr, &ba->v, &bb->v), 0));
	res = pvda_test_biv_coefs(&br->v);
	for (int l = 0; l < 4; ++l)
		for (int p = 0; p < SN; ++p)
			PVDA_ASSERT(PVDA_EQ(i64, res[l * 2 * SN + p], a[l * SN + p] - (l < 2 ? b[l * SN + p] : 0)));

	// b - a: limbs missing in b are read as 0
	PVDA_ASSERT(PVDA_EQ(int, pvda_biv_sub(module, &vr, &bb->v, &ba->v), 0));
	res = pvda_test_biv_coefs(&br->v);
	for (int l = 0; l < 4; ++l)
		for (int p = 0; p < SN; ++p)
			PVDA_ASSERT(PVDA_EQ(i64, res[l * 2 * SN + p], (l < 2 ? b[l * SN + p] : 0) - a[l * SN + p]));

	// In place: a - a = 0
	PVDA_ASSERT(PVDA_EQ(int, pvda_biv_sub(module, &ba->v, &ba->v, &ba->v), 0));
	a = pvda_test_biv_coefs(&ba->v);
	for (int i = 0; i < 4 * SN; ++i) PVDA_ASSERT(PVDA_EQ(i64, a[i], 0));

	pvda_biv_free(br);
	pvda_biv_free(bb);
	pvda_biv_free(ba);
	pvda_backend_free(module);
}

/** @brief res = a(X^p) mod X^n + 1, naively. */
static void naive_automorphism(int64_t* res, const int64_t* a, int64_t p, uint64_t n)
{
	memset(res, 0, n * sizeof(int64_t));
	uint64_t two_n = 2 * n;
	for (uint64_t i = 0; i < n; ++i)
	{
		int64_t pr = p % (int64_t)two_n;
		if (pr < 0) pr += (int64_t)two_n;
		uint64_t e = pvda_test_mulmod(i, (uint64_t)pr, two_n);
		if (e < n)
			res[e] += a[i];
		else
			res[e - n] -= a[i];
	}
}

PVDA_TEST(biv_ops, automorphism_matches_naive)
{
	PvdaBackend* module = small_module();
	PvdaBiv* ba         = pvda_biv_new(module, 3, SK);
	PvdaBiv* br         = pvda_biv_new(module, 3, SK);
	int64_t expected[SN];
	PVDA_ASSERT(ba && br);
	ASSERT_OK(pvda_biv_sample_uniform_pow2(module, pvda_test_rng(), &ba->v, 20));
	const int64_t* a = pvda_test_biv_coefs(&ba->v);

	static const int64_t ps[] = {1, 3, 5, -1, 2 * SN - 1, 2 * SN + 3};
	for (size_t k = 0; k < sizeof(ps) / sizeof(ps[0]); ++k)
	{
		PVDA_ASSERT_MSG(PVDA_EQ(int, pvda_biv_automorphism(module, &br->v, &ba->v, ps[k]), 0), "p = %" PRId64, ps[k]);
		const int64_t* res = pvda_test_biv_coefs(&br->v);
		for (int l = 0; l < 3; ++l)
		{
			naive_automorphism(expected, a + l * SN, ps[k], SN);
			for (int p = 0; p < SN; ++p)
				PVDA_ASSERT_MSG(PVDA_EQ(i64, res[l * SN + p], expected[p]), "p = %" PRId64 " limb %d coef %d", ps[k], l,
				                p);
		}
	}
	pvda_biv_free(br);
	pvda_biv_free(ba);
	pvda_backend_free(module);
}

PVDA_TEST(biv_ops, normalize_keeps_the_value_and_balances_digits)
{
	PvdaBackend* module               = small_module();
	const PvdaGlweParams params_val   = small_params();
	const PvdaGlweParams* params_glwe = &params_val;
	PvdaBiv* a                        = pvda_biv_new(module, params_glwe->nb_limbs_mask, SK);
	PvdaBiv* n                        = pvda_biv_new(module, params_glwe->nb_limbs_mask, SK);
	uint64_t before_c[SN], after_c[SN];
	PvdaTnx before = {.nn = SN, .ptr = before_c};
	PvdaTnx after  = {.nn = SN, .ptr = after_c};

	// Digits far outside [-2^(K-1), 2^(K-1)): carries must propagate across limbs (and wrap mod 1)
	ASSERT_OK(pvda_biv_sample_uniform_pow2(module, pvda_test_rng(), &a->v, 30));
	pvda_test_biv_set(&a->v, 0, 0, INT64_C(1) << 40);  // pure integer part on limb 0: vanishes mod 1
	ASSERT_OK(pvda_biv_to_tnx(module, &before, &a->v, 0));

	PVDA_ASSERT(PVDA_EQ(int, pvda_biv_normalize(module, &n->v, &a->v), 0));
	assert_digits_in(&n->v, -(INT64_C(1) << (SK - 1)), (INT64_C(1) << (SK - 1)) - 1);
	ASSERT_OK(pvda_biv_to_tnx(module, &after, &n->v, 0));
	for (int p = 0; p < SN; ++p) PVDA_ASSERT_MSG(PVDA_EQ(u64, after_c[p], before_c[p]), "coef %d", p);

	// Normalizing a normalized polynomial is the identity, in place too
	PVDA_ASSERT(PVDA_EQ(int, pvda_biv_normalize(module, &n->v, &n->v), 0));
	ASSERT_OK(pvda_biv_to_tnx(module, &after, &n->v, 0));
	for (int p = 0; p < SN; ++p) PVDA_ASSERT(PVDA_EQ(u64, after_c[p], before_c[p]));

	pvda_biv_free(a);
	pvda_biv_free(n);
	pvda_backend_free(module);
}

// =============================================
// |                                           |
// |          Univ -> Biv edge cases           |
// |                                           |
// =============================================

PVDA_TEST(znx_to_biv, value_is_m_over_2_pow_offset)
{
	PvdaBackend* module               = small_module();
	const PvdaGlweParams params_val   = small_params();
	const PvdaGlweParams* params_glwe = &params_val;
	uint64_t l_a                      = params_glwe->nb_limbs_mask;
	PvdaBiv* res                      = pvda_biv_new(module, l_a, SK);
	int64_t m_c[SN];
	uint64_t t_c[SN];
	PvdaZnx m = {.nn = SN, .ptr = m_c};
	PvdaTnx t = {.nn = SN, .ptr = t_c};
	for (int p = 0; p < SN; ++p) m_c[p] = (p % 2 ? -1 : 1) * ((INT64_C(0x123456789) * (p + 1)) % (INT64_C(1) << 40));
	m_c[0] = 0;
	m_c[1] = -1;
	m_c[2] = (INT64_C(1) << 40) - 1;

	// Exact as long as the offset fits in the K * l_a = 48 bits of precision
	static const int64_t offsets[] = {1, 12, 13, 47, 48};
	for (size_t k = 0; k < sizeof(offsets) / sizeof(offsets[0]); ++k)
	{
		PVDA_ASSERT(PVDA_EQ(int, pvda_znx_to_biv(module, &res->v, &m, offsets[k]), 0));
		assert_digits_in(&res->v, -(INT64_C(1) << (SK - 1)), INT64_C(1) << (SK - 1));
		ASSERT_OK(pvda_biv_to_tnx(module, &t, &res->v, 0));
		for (int p = 0; p < SN; ++p)
			PVDA_ASSERT_MSG(PVDA_EQ(u64, t_c[p], (uint64_t)m_c[p] << (64 - offsets[k])), "offset %" PRId64 " coef %d",
			                offsets[k], p);
	}

	// A ZnX polynomial is 0 on the torus: non-positive offsets give 0 (and overwrite previous content)
	for (int64_t off = 0; off >= -3; --off)
	{
		pvda_test_biv_set(&res->v, 0, 5, 77);
		PVDA_ASSERT(PVDA_EQ(int, pvda_znx_to_biv(module, &res->v, &m, off), 0));
		const int64_t* coefs = pvda_test_biv_coefs(&res->v);
		for (uint64_t i = 0; i < l_a * SN; ++i) PVDA_ASSERT_MSG(PVDA_EQ(i64, coefs[i], 0), "offset %" PRId64, off);
	}

	pvda_biv_free(res);
	pvda_backend_free(module);
}

PVDA_TEST(rnx_to_biv, edge_values)
{
	PvdaBackend* module               = small_module();
	const PvdaGlweParams params_val   = small_params();
	const PvdaGlweParams* params_glwe = &params_val;
	uint64_t l_a                      = params_glwe->nb_limbs_mask;
	PvdaBiv* res                      = pvda_biv_new(module, l_a, SK);
	double r_c[SN] = {0.0, -0.0, 3.0, -2.0, -0.25, 0.5, -0.5, 0x1p-48, -0x1p-48, 0x1p-60, 0.75, 1.25};
	// Expected torus values (truncated to 48 bits)
	const uint64_t expected[12] = {0,
	                               0,
	                               0,
	                               0,
	                               UINT64_C(3) << 62,
	                               UINT64_C(1) << 63,
	                               UINT64_C(1) << 63,
	                               UINT64_C(1) << 16,
	                               (uint64_t)-(INT64_C(1) << 16),
	                               0,
	                               UINT64_C(3) << 62,
	                               UINT64_C(1) << 62};
	uint64_t t_c[SN];
	PvdaRnx r = {.nn = SN, .ptr = r_c};
	PvdaTnx t = {.nn = SN, .ptr = t_c};

	pvda_test_biv_fill(&res->v, 1234);  // must be overwritten
	PVDA_ASSERT(PVDA_EQ(int, pvda_rnx_to_biv(module, &res->v, &r, 0), 0));
	assert_digits_in(&res->v, -(INT64_C(1) << (SK - 1)), INT64_C(1) << (SK - 1));
	ASSERT_OK(pvda_biv_to_tnx(module, &t, &res->v, 0));
	for (int p = 0; p < 12; ++p) PVDA_ASSERT_MSG(PVDA_EQ(u64, t_c[p], expected[p]), "coef %d (%a)", p, r_c[p]);
	for (int p = 12; p < SN; ++p) PVDA_ASSERT(PVDA_EQ(u64, t_c[p], 0));

	pvda_biv_free(res);
	pvda_backend_free(module);
}

PVDA_TEST(tnx_to_biv, strided_output_and_offsets)
{
	PvdaBackend* module = small_module();
	PvdaBiv* owner      = pvda_biv_new(module, 8, SK);
	PVDA_ASSERT(owner != NULL);
	PvdaBivView res = pvda_test_biv_get_even_limbs(owner);
	uint64_t in_c[SN], back_c[SN];
	PvdaTnx in   = {.nn = SN, .ptr = in_c};
	PvdaTnx back = {.nn = SN, .ptr = back_c};
	for (int p = 0; p < SN; ++p) in_c[p] = UINT64_C(0x9e3779b97f4a7c15) * (uint64_t)(p + 1);
	in_c[0] = 0;
	in_c[1] = UINT64_C(1) << 63;
	in_c[2] = UINT64_MAX;

	pvda_test_biv_fill(&owner->v, 99);
	PVDA_ASSERT(PVDA_EQ(int, pvda_tnx_to_biv(module, &res, &in, 0), 0));
	const int64_t* buf = pvda_test_biv_coefs(&owner->v);
	for (int l = 0; l < 4; ++l)
		for (int p = 0; p < SN; ++p) PVDA_ASSERT_MSG(PVDA_EQ(i64, buf[l * 2 * SN + SN + p], 99), "gap overwritten");
	assert_digits_in(&res, -(INT64_C(1) << (SK - 1)), INT64_C(1) << (SK - 1));

	// Back to TnX: equal up to the 48 bits of precision (the input LSB is dropped, then truncated)
	ASSERT_OK(pvda_biv_to_tnx(module, &back, &res, 0));
	for (int p = 0; p < SN; ++p)
		PVDA_ASSERT_MSG(PVDA_LE(u64, pvdai_tnx_get_torus_distance(back_c[p], in_c[p]), UINT64_C(1) << 16), "coef %d",
		                p);

	// bit_offset divides by 2^offset, and pvda_biv_to_tnx with the same offset multiplies back
	PVDA_ASSERT(PVDA_EQ(int, pvda_tnx_to_biv(module, &res, &in, 8), 0));
	ASSERT_OK(pvda_biv_to_tnx(module, &back, &res, 8));
	for (int p = 0; p < SN; ++p)
		PVDA_ASSERT_MSG(PVDA_LE(u64, pvdai_tnx_get_torus_distance(back_c[p], in_c[p]), UINT64_C(1) << 24), "coef %d",
		                p);

	pvda_biv_free(owner);
	pvda_backend_free(module);
}

PVDA_TEST(biv_to_tnx, digit_weights)
{
	PvdaBackend* module               = small_module();
	const PvdaGlweParams params_val   = small_params();
	const PvdaGlweParams* params_glwe = &params_val;
	PvdaBiv* pol                      = pvda_biv_new(module, params_glwe->nb_limbs_mask, SK);
	uint64_t t_c[SN];
	PvdaTnx t = {.nn = SN, .ptr = t_c};
	// Coefficient p has a single digit 1 on limb p % 4: value 2^(-K (limb + 1))
	for (int p = 0; p < SN; ++p) pvda_test_biv_set(&pol->v, (uint64_t)p % 4, (uint64_t)p, (p / 4) % 2 ? -1 : 1);
	ASSERT_OK(pvda_biv_to_tnx(module, &t, &pol->v, 0));
	for (int p = 0; p < SN; ++p)
	{
		uint64_t w = UINT64_C(1) << (64 - SK * (p % 4 + 1));
		PVDA_ASSERT_MSG(PVDA_EQ(u64, t_c[p], (p / 4) % 2 ? -w : w), "coef %d", p);
	}
	// Positive offset multiplies by 2^offset, negative divides
	ASSERT_OK(pvda_biv_to_tnx(module, &t, &pol->v, 4));
	PVDA_ASSERT(PVDA_EQ(u64, t_c[1], UINT64_C(1) << (64 - 2 * SK + 4)));
	ASSERT_OK(pvda_biv_to_tnx(module, &t, &pol->v, -4));
	PVDA_ASSERT(PVDA_EQ(u64, t_c[1], UINT64_C(1) << (64 - 2 * SK - 4)));
	// A digit shifted beyond the 64 bits disappears
	ASSERT_OK(pvda_biv_to_tnx(module, &t, &pol->v, -64));
	PVDA_ASSERT(PVDA_EQ(u64, t_c[0], 0));
	pvda_biv_free(pol);
	pvda_backend_free(module);
}

// =============================================
// |                                           |
// |          DFT and prepared forms           |
// |                                           |
// =============================================

PVDA_TEST(biv_dft, round_trip)
{
	PvdaBackend* module               = small_module();
	const PvdaGlweParams params_val   = small_params();
	const PvdaGlweParams* params_glwe = &params_val;
	uint64_t l_a                      = params_glwe->nb_limbs_mask;
	PvdaBiv* a                        = pvda_biv_new(module, l_a, SK);
	PvdaBiv* back                     = pvda_biv_new(module, l_a, SK);
	PvdaBivDft* dft                   = pvda_biv_dft_new(module, l_a);
	PvdaBivDft* dft2                  = pvda_biv_dft_new(module, 7);
	PVDA_ASSERT((dft) != NULL);
	PVDA_ASSERT((dft2) != NULL);

	ASSERT_OK(pvda_biv_sample_uniform_pow2(module, pvda_test_rng(), &a->v, 30));
	PVDA_ASSERT(PVDA_EQ(int, pvda_biv_coef_to_dft(module, dft, &a->v, l_a), 0));
	PVDA_ASSERT(PVDA_EQ(int, pvda_biv_dft_to_coef(module, &back->v, dft, l_a), 0));
	PVDA_ASSERT(pvda_test_biv_is_equal(&back->v, &a->v));

	pvda_biv_dft_free(module, dft2);
	pvda_biv_dft_free(module, dft);
	pvda_biv_free(back);
	pvda_biv_free(a);
	pvda_backend_free(module);
}

PVDA_TEST(biv_prep, prepared_vector_gives_the_same_vmp)
{
	PvdaBackend* module               = small_module();
	PvdaRng* rng                      = pvda_test_rng();
	const PvdaGlweParams params_val   = small_params();
	const PvdaGlweParams* params_glwe = &params_val;
	const uint64_t nrows = params_glwe->nb_limbs_mask, ncols = 2;

	PvdaBiv* a          = pvda_biv_new(module, nrows, SK);
	PvdaBiv* mat        = pvda_biv_new(module, nrows * ncols, SK);
	PvdaMatPrep* pmat   = pvdai_mat_prep_new(module, nrows, ncols);
	PvdaBivPrep* a_prep = pvda_biv_prep_new(module, nrows);
	PvdaBivPrep* other  = pvda_biv_prep_new(module, 3);
	PvdaBivDft* r1      = pvdai_biv_dft_new(module, ncols);
	PvdaBivDft* r2      = pvdai_biv_dft_new(module, ncols);
	PvdaBiv* c1         = pvda_biv_new(module, ncols, SK);
	PvdaBiv* c2         = pvda_biv_new(module, ncols, SK);
	PVDA_ASSERT((a_prep) != NULL);
	PVDA_ASSERT((other) != NULL);

	ASSERT_OK(pvda_biv_sample_uniform_pow2(module, rng, &a->v, 12));
	ASSERT_OK(pvda_biv_sample_uniform_pow2(module, rng, &mat->v, 12));
	PVDA_ASSERT(PVDA_EQ(int, pvdai_mat_coef_to_prep(module, pmat, &mat->v, nrows, ncols, NULL), 0));

	PVDA_ASSERT(PVDA_EQ(int, pvdai_biv_vmp(module, r1, ncols, &a->v, pmat, nrows, ncols, NULL), 0));
	PVDA_ASSERT(PVDA_EQ(int, pvda_biv_coef_to_prep(module, a_prep, &a->v, nrows), 0));
	PVDA_ASSERT(PVDA_EQ(int, pvdai_biv_prep_vmp(module, r2, ncols, a_prep, nrows, pmat, nrows, ncols, NULL), 0));
	PVDA_ASSERT(PVDA_EQ(int, pvdai_biv_dft_to_coef(module, &c1->v, r1, ncols, NULL), 0));
	PVDA_ASSERT(PVDA_EQ(int, pvdai_biv_dft_to_coef(module, &c2->v, r2, ncols, NULL), 0));
	PVDA_ASSERT(pvda_test_biv_is_equal(&c1->v, &c2->v));

	pvda_biv_free(c2);
	pvda_biv_free(c1);
	pvdai_biv_dft_free(module, r2);
	pvdai_biv_dft_free(module, r1);
	pvda_biv_prep_free(module, other);
	pvda_biv_prep_free(module, a_prep);
	pvdai_mat_prep_free(module, pmat);
	pvda_biv_free(mat);
	pvda_biv_free(a);
	pvda_backend_free(module);
}

PVDA_TEST(biv_mem, copy_sizes_and_aliasing)
{
	PvdaBackend* module = small_module();
	PvdaBiv* a          = pvda_biv_new(module, 3, SK);
	PvdaBiv* shorter    = pvda_biv_new(module, 2, SK);
	PvdaBiv* longer     = pvda_biv_new(module, 5, SK);
	PVDA_ASSERT(a && shorter && longer);
	ASSERT_OK(pvda_biv_sample_uniform(module, pvda_test_rng(), &a->v));
	ASSERT_OK(pvda_biv_sample_uniform(module, pvda_test_rng(), &longer->v));
	const int64_t* src = pvda_test_biv_coefs(&a->v);

	ASSERT_OK(pvda_biv_copy(module, &shorter->v, &a->v));
	const int64_t* dst = pvda_test_biv_coefs(&shorter->v);
	for (uint64_t i = 0; i < 2 * SN; ++i) PVDA_ASSERT(PVDA_EQ(i64, dst[i], src[i]));

	ASSERT_OK(pvda_biv_copy(module, &longer->v, &a->v));
	dst = pvda_test_biv_coefs(&longer->v);
	for (uint64_t i = 0; i < 5 * SN; ++i) PVDA_ASSERT(PVDA_EQ(i64, dst[i], i < 3 * SN ? src[i] : 0));

	ASSERT_OK(pvda_biv_copy(module, &longer->v, &longer->v));
	dst = pvda_test_biv_coefs(&longer->v);
	for (uint64_t i = 0; i < 5 * SN; ++i) PVDA_ASSERT(PVDA_EQ(i64, dst[i], i < 3 * SN ? src[i] : 0));

	pvda_biv_free(longer);
	pvda_biv_free(shorter);
	pvda_biv_free(a);
	pvda_backend_free(module);
}

PVDA_TEST(biv_mem, load_store_strided)
{
	PvdaBackend* module = small_module();
	PvdaBiv* owner      = pvda_biv_new(module, 4, SK);
	PVDA_ASSERT(owner != NULL);
	// Limbs 0 and 2 of owner, as in a GLWE with one mask polynomial
	PvdaBivView v = pvda_test_biv_get_even_limbs(owner);
	int64_t src[2 * SN], dst[2 * SN];
	for (int i = 0; i < 2 * SN; ++i) src[i] = i + 1;

	ASSERT_OK(pvda_biv_load(module, &v, src));
	const int64_t* limbs = pvda_test_biv_coefs(&owner->v);
	for (int i = 0; i < SN; ++i)
	{
		PVDA_ASSERT(PVDA_EQ(i64, limbs[i], src[i]));
		PVDA_ASSERT(PVDA_EQ(i64, limbs[SN + i], 0));
		PVDA_ASSERT(PVDA_EQ(i64, limbs[2 * SN + i], src[SN + i]));
		PVDA_ASSERT(PVDA_EQ(i64, limbs[3 * SN + i], 0));
	}
	ASSERT_OK(pvda_biv_store(module, dst, &v));
	for (int i = 0; i < 2 * SN; ++i) PVDA_ASSERT(PVDA_EQ(i64, dst[i], src[i]));

	pvda_biv_free(owner);
	pvda_backend_free(module);
}

PVDA_TEST(biv_mem, rejects_foreign_views)
{
	PvdaBackend* module = small_module();
	PvdaBackend* other  = pvda_test_backend(SN);
	PvdaBackend* larger = pvda_test_backend(2 * SN);
	PvdaBiv* a          = pvda_biv_new(module, 2, SK);
	PvdaBiv* b          = pvda_biv_new(other, 2, SK);
	PvdaBiv* c          = pvda_biv_new(larger, 2, SK);
	PVDA_ASSERT(a && b && c);

	PVDA_ASSERT(PVDA_EQ(int, pvda_biv_add(module, &a->v, &a->v, &b->v), PVDA_STATUS_INVALID_ARGUMENT));
	PVDA_ASSERT(PVDA_EQ(int, pvda_biv_copy(module, &a->v, &c->v), PVDA_STATUS_SIZE_MISMATCH));

	PvdaBiv* other_base = pvda_biv_new(module, 2, SK + 1);
	PVDA_ASSERT(other_base != NULL);
	PVDA_ASSERT(PVDA_EQ(int, pvda_biv_normalize(module, &a->v, &other_base->v), PVDA_STATUS_INVALID_ARGUMENT));

	pvda_biv_free(other_base);
	pvda_biv_free(c);
	pvda_biv_free(b);
	pvda_biv_free(a);
	pvda_backend_free(larger);
	pvda_backend_free(other);
	pvda_backend_free(module);
}

PVDA_TEST(biv_mem, copies_between_backends)
{
	PvdaBackend* src = small_module();
	PvdaBackend* dst = pvda_test_backend(SN);
	PvdaBiv* a       = pvda_biv_new(src, 3, SK);
	ASSERT_OK(pvda_biv_sample_uniform(src, pvda_test_rng(), &a->v));

	for (uint64_t limbs = 1; limbs <= 5; ++limbs)
	{
		// Limbs 0, 2, 4... of owner: an output with a stride, whose other limbs stay as they are
		PvdaBiv* owner = pvda_biv_new(dst, 2 * limbs, SK);
		pvda_test_biv_fill(&owner->v, 7);
		PvdaBivView res = pvda_test_biv_get_even_limbs(owner);
		ASSERT_OK(pvda_biv_copy(dst, &res, &a->v));
		const int64_t* a_coefs   = pvda_test_biv_coefs(&a->v);
		const int64_t* res_coefs = pvda_test_biv_coefs(&owner->v);
		for (uint64_t i = 0; i < limbs; ++i)
			for (uint64_t p = 0; p < SN; ++p)
			{
				PVDA_ASSERT(PVDA_EQ(i64, res_coefs[i * 2 * SN + p], i < 3 ? a_coefs[i * SN + p] : 0));
				PVDA_ASSERT(PVDA_EQ(i64, res_coefs[(i * 2 + 1) * SN + p], 7));
			}
		pvda_biv_free(owner);
	}

	// The backend given is the one of the output
	PvdaBiv* b = pvda_biv_new(dst, 3, SK);
	PVDA_ASSERT(PVDA_EQ(int, pvda_biv_copy(src, &b->v, &a->v), PVDA_STATUS_INVALID_ARGUMENT));
	PvdaBivView no_backend = a->v;
	no_backend.backend     = NULL;
	PVDA_ASSERT(PVDA_EQ(int, pvda_biv_copy(dst, &b->v, &no_backend), PVDA_STATUS_INVALID_ARGUMENT));

	pvda_biv_free(b);
	pvda_biv_free(a);
	pvda_backend_free(dst);
	pvda_backend_free(src);
}

/** @brief The operations of biv.h with one output, on inputs a and b. */
static int run_biv_op(const PvdaBackend* be, int op, const PvdaBivView* res, const PvdaBivView* a, const PvdaBivView* b)
{
	switch (op)
	{
		case 0:
			return pvda_biv_add(be, res, a, b);
		case 1:
			return pvda_biv_sub(be, res, a, b);
		case 2:
			return pvda_biv_neg(be, res, a);
		case 3:
			return pvda_biv_normalize(be, res, a);
		case 4:
			return pvda_biv_automorphism(be, res, a, 5);
		case 5:
			return pvda_biv_automorphism(be, res, a, -1);
		case 6:
			return pvda_biv_rotate(be, res, a, 11);
		default:
			return pvda_biv_rotate(be, res, a, -(SN + 3));
	}
}

PVDA_TEST(biv_mem, outputs_can_be_inputs)
{
	PvdaBackend* module = small_module();
	PvdaBiv* a          = pvda_biv_new(module, 3, SK);
	PvdaBiv* b          = pvda_biv_new(module, 3, SK);
	PvdaBiv* ref        = pvda_biv_new(module, 3, SK);
	PvdaBiv* x          = pvda_biv_new(module, 3, SK);
	// Limbs larger than the base, so that the normalization has carries
	ASSERT_OK(pvda_biv_sample_uniform_pow2(module, pvda_test_rng(), &a->v, SK + 6));
	ASSERT_OK(pvda_biv_sample_uniform_pow2(module, pvda_test_rng(), &b->v, SK + 6));

	for (int op = 0; op < 8; ++op)
	{
		ASSERT_OK(run_biv_op(module, op, &ref->v, &a->v, &b->v));
		ASSERT_OK(pvda_biv_copy(module, &x->v, &a->v));
		ASSERT_OK(run_biv_op(module, op, &x->v, &x->v, &b->v));
		PVDA_ASSERT_MSG(pvda_test_biv_is_equal(&ref->v, &x->v), "op %d, output = a", op);
		if (op > 1) continue;
		ASSERT_OK(pvda_biv_copy(module, &x->v, &b->v));
		ASSERT_OK(run_biv_op(module, op, &x->v, &a->v, &x->v));
		PVDA_ASSERT_MSG(pvda_test_biv_is_equal(&ref->v, &x->v), "op %d, output = b", op);
		ASSERT_OK(run_biv_op(module, op, &ref->v, &a->v, &a->v));
		ASSERT_OK(pvda_biv_copy(module, &x->v, &a->v));
		ASSERT_OK(run_biv_op(module, op, &x->v, &x->v, &x->v));
		PVDA_ASSERT_MSG(pvda_test_biv_is_equal(&ref->v, &x->v), "op %d, output = a = b", op);
	}

	pvda_biv_free(x);
	pvda_biv_free(ref);
	pvda_biv_free(b);
	pvda_biv_free(a);
	pvda_backend_free(module);
}

PVDA_TEST(biv_mem, rejects_empty_views)
{
	PvdaBackend* module = small_module();
	PvdaRng* rng        = pvda_test_rng();
	PvdaBiv* a          = pvda_biv_new(module, 2, SK);
	PVDA_ASSERT(a != NULL);
	PvdaBivView empty = a->v;
	empty.nb_limbs    = 0;

	PVDA_ASSERT(PVDA_EQ(int, pvda_biv_sample_binomial(module, rng, &empty, 4), PVDA_STATUS_INVALID_ARGUMENT));
	PVDA_ASSERT(PVDA_EQ(int, pvda_biv_sample_uniform(module, rng, &empty), PVDA_STATUS_INVALID_ARGUMENT));
	PvdaTnx* t = pvda_tnx_new(SN);
	PVDA_ASSERT(t != NULL);
	PVDA_ASSERT(PVDA_EQ(int, pvda_tnx_to_biv(module, &empty, t, 0), PVDA_STATUS_INVALID_ARGUMENT));

	uint64_t word      = 0;
	PvdaZnxMp no_words = {.nn = 1, .nb_words = 0, .ptr = &word};
	PvdaBackend* tiny  = pvda_test_backend(1);
	PvdaBiv* one       = tiny ? pvda_biv_new(tiny, 1, SK) : NULL;
	if (one)
	{
		PVDA_ASSERT(PVDA_EQ(int, pvda_znx_mp_to_biv(tiny, &one->v, &no_words, 0), PVDA_STATUS_INVALID_ARGUMENT));
		PVDA_ASSERT(PVDA_EQ(int, pvda_biv_to_znx_mp(tiny, &no_words, &one->v, 0), PVDA_STATUS_INVALID_ARGUMENT));
	}

	pvda_biv_free(one);
	pvda_backend_free(tiny);
	pvda_tnx_free(t);
	pvda_biv_free(a);
	pvda_backend_free(module);
}

PVDA_TEST(rnx_to_biv, rejects_non_finite)
{
	PvdaBackend* module = small_module();
	PvdaBiv* a          = pvda_biv_new(module, 2, SK);
	PvdaRnx* x          = pvda_rnx_new(SN);
	PVDA_ASSERT(a && x);
	x->ptr[3] = INFINITY;
	PVDA_ASSERT(PVDA_EQ(int, pvda_rnx_to_biv(module, &a->v, x, 0), PVDA_STATUS_INVALID_ARGUMENT));
	x->ptr[3] = NAN;
	PVDA_ASSERT(PVDA_EQ(int, pvda_rnx_to_biv(module, &a->v, x, 0), PVDA_STATUS_INVALID_ARGUMENT));
	pvda_rnx_free(x);
	pvda_biv_free(a);
	pvda_backend_free(module);
}

PVDA_TEST(rnx_to_biv, integers_and_tiny_values_are_zero)
{
	PvdaBackend* module = small_module();
	PvdaBiv* a          = pvda_biv_new(module, 2, 1);
	PvdaRnx* x          = pvda_rnx_new(SN);
	PVDA_ASSERT(a && x);
	ASSERT_OK(pvda_biv_sample_uniform(module, pvda_test_rng(), &a->v));
	x->ptr[0] = ldexp(1.0, 70);
	x->ptr[1] = -ldexp(3.0, 60);
	x->ptr[2] = 0.25;
	x->ptr[3] = ldexp(1.0, -300);
	// 0.25 * 2^63 is an integer, the others are integers or far below the last limb
	ASSERT_OK(pvda_rnx_to_biv(module, &a->v, x, -63));
	const int64_t* coefs = pvda_test_biv_coefs(&a->v);
	for (uint64_t i = 0; i < 2 * SN; ++i) PVDA_ASSERT(PVDA_EQ(i64, coefs[i], 0));
	pvda_rnx_free(x);
	pvda_biv_free(a);
	pvda_backend_free(module);
}

PVDA_TEST(biv_conversions, reject_out_of_range_offsets)
{
	const int64_t offsets[] = {INT64_MIN, -(INT64_C(1) << 30) - 1, (INT64_C(1) << 30) + 1, INT64_MAX};
	PvdaBackend* module     = small_module();
	PvdaBiv* a              = pvda_biv_new(module, 2, 19);
	PvdaRnx* r              = pvda_rnx_new(SN);
	PvdaTnx* t              = pvda_tnx_new(SN);
	PvdaZnx* z              = pvda_znx_new(SN);
	PvdaZnxMp* mp           = pvda_znx_mp_new(SN, 1);
	PVDA_ASSERT(a && r && t && z && mp);
	for (size_t i = 0; i < sizeof(offsets) / sizeof(offsets[0]); ++i)
	{
		int64_t o = offsets[i];
		PVDA_ASSERT(PVDA_EQ(int, pvda_rnx_to_biv(module, &a->v, r, o), PVDA_STATUS_INVALID_ARGUMENT));
		PVDA_ASSERT(PVDA_EQ(int, pvda_tnx_to_biv(module, &a->v, t, o), PVDA_STATUS_INVALID_ARGUMENT));
		PVDA_ASSERT(PVDA_EQ(int, pvda_znx_to_biv(module, &a->v, z, o), PVDA_STATUS_INVALID_ARGUMENT));
		PVDA_ASSERT(PVDA_EQ(int, pvda_znx_mp_to_biv(module, &a->v, mp, o), PVDA_STATUS_INVALID_ARGUMENT));
		PVDA_ASSERT(PVDA_EQ(int, pvda_biv_to_rnx(module, r, &a->v, o), PVDA_STATUS_INVALID_ARGUMENT));
		PVDA_ASSERT(PVDA_EQ(int, pvda_biv_to_tnx(module, t, &a->v, o), PVDA_STATUS_INVALID_ARGUMENT));
		PVDA_ASSERT(PVDA_EQ(int, pvda_biv_to_znx_mp(module, mp, &a->v, o), PVDA_STATUS_INVALID_ARGUMENT));
	}
	pvda_znx_mp_free(mp);
	pvda_znx_free(z);
	pvda_tnx_free(t);
	pvda_rnx_free(r);
	pvda_biv_free(a);
	pvda_backend_free(module);
}

PVDA_TEST(znx_mp_to_biv, base_63)
{
	PvdaBackend* module = small_module();
	PvdaBiv* a          = pvda_biv_new(module, 1, 63);
	PvdaZnxMp* x        = pvda_znx_mp_new(SN, 1);
	PVDA_ASSERT(a && x);
	x->ptr[0] = 1ULL << 62;
	// The only limb holds bits [0, 63) of x: 2^62 is half the base, balanced to -2^62
	ASSERT_OK(pvda_znx_mp_to_biv(module, &a->v, x, 63));
	const int64_t* coefs = pvda_test_biv_coefs(&a->v);
	PVDA_ASSERT(PVDA_EQ(i64, coefs[0], -(INT64_C(1) << 62)));
	for (uint64_t i = 1; i < SN; ++i) PVDA_ASSERT(PVDA_EQ(i64, coefs[i], 0));
	pvda_znx_mp_free(x);
	pvda_biv_free(a);
	pvda_backend_free(module);
}

PVDA_TEST(biv_conversions, reject_out_of_range_bases)
{
	PvdaBackend* module = small_module();
	PvdaBiv* a          = pvda_biv_new(module, 2, SK);
	PvdaTnx* t          = pvda_tnx_new(SN);
	PvdaBivView v       = a->v;
	const uint64_t b[2] = {0, 64};
	for (int i = 0; i < 2; ++i)
	{
		v.log2_base = b[i];
		PVDA_ASSERT(PVDA_EQ(int, pvda_tnx_to_biv(module, &v, t, 0), PVDA_STATUS_INVALID_ARGUMENT));
		PVDA_ASSERT(PVDA_EQ(int, pvda_biv_to_tnx(module, t, &v, 0), PVDA_STATUS_INVALID_ARGUMENT));
	}
	pvda_tnx_free(t);
	pvda_biv_free(a);
	pvda_backend_free(module);
}
