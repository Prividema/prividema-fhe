
#include <inttypes.h>
#include <stdint.h>
#include <string.h>

#include "adapter/backend_internal.h"
#include "pvda/glwe/dft.h"
#include "pvda/glwe/glwe.h"
#include "pvda/glwe/params.h"
#include "pvda/poly/biv.h"
#include "pvda/poly/sample.h"
#include "pvda/poly/univ.h"
#include "pvda_test.h"
#include "test_utils.h"

#define NLIMBSBASE (params_glwe->k * params_glwe->nb_limbs_mask + params_glwe->nb_limbs_body)
//! COMMON PART (begin)

/** @brief Limbs uniform in [-2^(log2_base - 2), 2^(log2_base - 2)). */
static void sample_limbs(const PvdaBackend* module, PvdaGlwe* res)
{
	const PvdaBivView limbs = pvda_glwe_get_biv(&res->v);
	PVDA_ASSERT(pvda_biv_sample_uniform_pow2(module, pvda_test_rng(), &limbs, limbs.log2_base - 1) == 0);
}

/**
 * @brief Tests whether new_glwe returns a non-NULL pointer.
 */
PVDA_TEST_P(new_glwe, basic, PvdaTstParams, default_params_fn)
{
	// Parameters
	INIT_PVDA_PARAMS_GLWE(param);
	PvdaGlwe* glwe = pvda_glwe_new(module, params_glwe);

	// Asserts new_glwe allocates a non-NULL glwe
	PVDA_ASSERT(PVDA_EQ(int, (glwe != NULL) && (glwe->v.ptr != NULL), 1));

	// Clean up
	pvda_glwe_free(glwe);

	DELETE_PVDA_PARAMS_GLWE;
}

/**
 * @brief Tests whether pvda_glwe_add adds two bivGLWE ciphertexts.
 *
 */
PVDA_TEST_P(pvda_glwe_add, basic, PvdaTstParams, default_params_fn)
{
	INIT_PVDA_PARAMS_GLWE(param);

	// Variables
	PvdaGlwe* glwe_lhs     = pvda_glwe_new(module, params_glwe);
	PvdaGlwe* glwe_rhs     = pvda_glwe_new(module, params_glwe);
	PvdaGlwe* sum_computed = pvda_glwe_new(module, params_glwe);

	// Draws in Zn[X] the bivGLWE's bivariate elements
	sample_limbs(module, glwe_lhs);
	sample_limbs(module, glwe_rhs);

	// Computes glwe_lhs + glwe_rhs
	pvda_glwe_add(module, &sum_computed->v, &glwe_lhs->v, &glwe_rhs->v);

	// Asserts sum_computed = glwe_lhs + glwe_rhs
	const int64_t* sum = pvda_test_glwe_coefs(&sum_computed->v);
	const int64_t* lhs = pvda_test_glwe_coefs(&glwe_lhs->v);
	const int64_t* rhs = pvda_test_glwe_coefs(&glwe_rhs->v);
	for (uint64_t t = 0; t < (params_glwe->nb_limbs * params_glwe->nn); t++)
		PVDA_ASSERT(PVDA_EQ(i64, sum[t], lhs[t] + rhs[t]));

	// Clean up
	pvda_glwe_free(glwe_lhs);
	pvda_glwe_free(glwe_rhs);
	pvda_glwe_free(sum_computed);

	DELETE_PVDA_PARAMS_GLWE;
}

/**
 * @brief Tests whether copy_glwe works for equally sized glwes
 *
 */
PVDA_TEST_P(copy_glwe, basic, PvdaTstParams, default_params_fn)
{
	INIT_PVDA_PARAMS_GLWE(param);

	PvdaGlwe* glwe_dst = pvda_glwe_new(module, params_glwe);
	PvdaGlwe* glwe_src = pvda_glwe_new(module, params_glwe);

	// Fills the source glwe glwe_src with random data
	sample_limbs(module, glwe_src);

	// Copies glwe_src to glwe_dst
	pvda_glwe_copy(module, &glwe_dst->v, &glwe_src->v);

	// Checks that glwe_dst is equal to glwe_src
	PVDA_ASSERT(pvda_test_glwe_is_equal(&glwe_dst->v, &glwe_src->v));

	pvda_glwe_free(glwe_dst);
	pvda_glwe_free(glwe_src);

	DELETE_PVDA_PARAMS_GLWE;
}

/**
 * @brief Tests whether copy_glwe works for a source larger than the destination
 *
 */
PVDA_TEST_P(copy_glwe, src_gt_dst, PvdaTstParams, default_params_fn)
{
	INIT_PVDA_PARAMS_GLWE(param);

	PvdaGlwe* glwe_src = pvda_glwe_new(module, params_glwe);
	// One limb less for every polynomial (keeps a supported layout: l_b in {l_a - 1, l_a})
	PvdaGlweParams dst_params_val =
	    pvda_test_glwe_params(param->nn, param->k, param->kappa, param->nb_limbs - (param->k + 1));
	const PvdaGlweParams* dst_params = &dst_params_val;
	PVDA_ASSERT((dst_params) != NULL);
	PvdaGlwe* glwe_dst = pvda_glwe_new(module, dst_params);

	// Fills the source glwe glwe_src with random data
	sample_limbs(module, glwe_src);

	// Copies glwe_src to glwe_dst
	pvda_glwe_copy(module, &glwe_dst->v, &glwe_src->v);

	// Checks that glwe_dst is equal to glwe_src up to glwe_dst precision
	const int64_t* dst = pvda_test_glwe_coefs(&glwe_dst->v);
	const int64_t* src = pvda_test_glwe_coefs(&glwe_src->v);
	for (uint64_t t = 0; t < (dst_params->nb_limbs * dst_params->nn); t++) PVDA_ASSERT(PVDA_EQ(i64, dst[t], src[t]));

	pvda_glwe_free(glwe_dst);
	pvda_glwe_free(glwe_src);

	DELETE_PVDA_PARAMS_GLWE;
}

/**
 * @brief Tests whether copy_glwe works for a source smaller than the destination
 *
 */
PVDA_TEST_P(copy_glwe, src_lt_dst, PvdaTstParams, default_params_fn)
{
	INIT_PVDA_PARAMS_GLWE(param);

	PvdaGlwe* glwe_src = pvda_glwe_new(module, params_glwe);
	PvdaGlweParams dst_params_val =
	    pvda_test_glwe_params(param->nn, param->k, param->kappa, param->nb_limbs + param->k + 1);
	const PvdaGlweParams* dst_params = &dst_params_val;
	PvdaGlwe* glwe_dst               = pvda_glwe_new(module, dst_params);

	// Fills the source glwe glwe_src with random data
	sample_limbs(module, glwe_src);

	// Copies glwe_src to glwe_dst
	pvda_glwe_copy(module, &glwe_dst->v, &glwe_src->v);
	const int64_t* dst = pvda_test_glwe_coefs(&glwe_dst->v);
	const int64_t* src = pvda_test_glwe_coefs(&glwe_src->v);
	uint64_t t;
	// Checks that the beginning (up to glwe_src precision) of glwe_dst is equal to glwe_src
	for (t = 0; t < (params_glwe->nb_limbs * params_glwe->nn); t++) PVDA_ASSERT(PVDA_EQ(i64, dst[t], src[t]));
	// Checks that the remaining elements of glwe_dst are 0
	for (; t < (dst_params->nb_limbs * dst_params->nn); t++) PVDA_ASSERT(PVDA_EQ(i64, dst[t], 0));

	pvda_glwe_free(glwe_dst);
	pvda_glwe_free(glwe_src);

	DELETE_PVDA_PARAMS_GLWE;
}

/**
 * @brief Tests whether pvda_glwe_sub subtracts two bivGLWE ciphertexts.
 *
 */
PVDA_TEST_P(pvda_glwe_sub, basic, PvdaTstParams, default_params_fn)
{
	INIT_PVDA_PARAMS_GLWE(param);

	// Variables
	PvdaGlwe* glwe_lhs     = pvda_glwe_new(module, params_glwe);
	PvdaGlwe* glwe_rhs     = pvda_glwe_new(module, params_glwe);
	PvdaGlwe* sub_observed = pvda_glwe_new(module, params_glwe);

	// Draws in Zn[X] the bivGLWE's bivariate elements
	sample_limbs(module, glwe_lhs);
	sample_limbs(module, glwe_rhs);

	// Computes glwe_lhs - glwe_rhs
	pvda_glwe_sub(module, &sub_observed->v, &glwe_lhs->v, &glwe_rhs->v);

	// Asserts sum_computed = glwe_lhs - glwe_rhs
	const int64_t* diff = pvda_test_glwe_coefs(&sub_observed->v);
	const int64_t* lhs  = pvda_test_glwe_coefs(&glwe_lhs->v);
	const int64_t* rhs  = pvda_test_glwe_coefs(&glwe_rhs->v);
	for (uint64_t t = 0; t < (params_glwe->nb_limbs * params_glwe->nn); t++)
		PVDA_ASSERT(PVDA_EQ(i64, diff[t], lhs[t] - rhs[t]));

	// Clean up
	pvda_glwe_free(glwe_lhs);
	pvda_glwe_free(glwe_rhs);
	pvda_glwe_free(sub_observed);

	DELETE_PVDA_PARAMS_GLWE;
}

/** @brief Asserts that each limb of res is u times the same limb of a. */
static void assert_products(const PvdaBackend* module, const PvdaGlwe* res, const PvdaZnx* u, const PvdaGlwe* a)
{
	const uint64_t nn        = u->nn;
	const int64_t* res_coefs = pvda_test_glwe_coefs(&res->v);
	const int64_t* a_coefs   = pvda_test_glwe_coefs(&a->v);
	PvdaZnx* limb            = pvda_znx_new(nn);
	PvdaZnx* expected        = pvda_znx_new(nn);
	PVDA_ASSERT(limb && expected);
	for (uint64_t i = 0; i < a->v.params.nb_limbs; ++i)
	{
		memcpy(limb->ptr, a_coefs + i * nn, nn * sizeof(int64_t));
		PVDA_ASSERT(pvdai_znx_mul(module, expected, u, limb, NULL) == 0);
		for (uint64_t p = 0; p < nn; ++p)
			PVDA_ASSERT_MSG(PVDA_EQ(i64, res_coefs[i * nn + p], expected->ptr[p]), "limb %" PRIu64, i);
	}
	pvda_znx_free(expected);
	pvda_znx_free(limb);
}

/**
 * @brief Tests whether glwe_mult_const multiply a bivGLWE ciphertext by a ZnX polynomial.
 */
static void check_mul_poly(PvdaTstParams* param)
{
	INIT_PVDA_PARAMS_GLWE(param);

	// Variables
	PvdaGlwe* prod_computed = pvda_glwe_new(module, params_glwe);
	PvdaGlwe* glwe          = pvda_glwe_new(module, params_glwe);
	PvdaZnx* u              = pvda_znx_new(params_glwe->nn);
	PvdaZnxPrep* u_prep     = pvda_znx_prep_new(module);

	// Draws uniformly the bivGLWE ciphertext and the ZnX polynomial
	sample_limbs(module, glwe);

	// Draws in Zn[X] the polynomial u
	pvda_znx_sample_uniform_pow2(pvda_test_rng(), u, params_glwe->log2_base - 1);

	// Computes u in the DFT domain
	pvda_znx_coef_to_prep(module, u_prep, u);

	// Computes u * glwe
	pvda_glwe_mul_poly(module, &prod_computed->v, &glwe->v, u_prep);

	// Asserts prod_computed = u * glwe
	assert_products(module, prod_computed, u, glwe);

	// Clean up
	pvda_znx_free(u);
	pvda_znx_prep_free(module, u_prep);
	pvda_glwe_free(glwe);
	pvda_glwe_free(prod_computed);

	DELETE_PVDA_PARAMS_GLWE;
}

PVDA_TEST_P(glwe_mult_const, without_normalization, PvdaTstParams, default_params_fn) { check_mul_poly(param); }

PVDA_TEST_P(glwe_mult_const, full_scale, PvdaTstParams, full_scale_params_fn) { check_mul_poly(param); }

//! bivGLWE IN DFT PART (begin)

/**
 * @brief Tests whether pvda_glwe_dft_new returns a non-NULL pointer.
 */
PVDA_TEST_P(pvda_glwe_dft_new, basic, PvdaTstParams, default_params_fn)
{
	INIT_PVDA_PARAMS_GLWE(param);

	PvdaGlweDft* glwe = pvda_glwe_dft_new(module, params_glwe);
	// Asserts that the glwe is not null and its internal vector is also not null
	PVDA_ASSERT(PVDA_EQ(int, (glwe != NULL) && (glwe->dft != NULL), 1));

	pvda_glwe_dft_free(glwe);

	DELETE_PVDA_PARAMS_GLWE;
}

PVDA_TEST_P(pvda_glwe_dft_add, basic, PvdaTstParams, default_params_fn)
{
	INIT_PVDA_PARAMS_GLWE(param);

	uint64_t n_limbs = params_glwe->nb_limbs;

	PvdaGlweDft* glwe_lhs_dft     = pvda_glwe_dft_new(module, params_glwe);
	PvdaGlweDft* glwe_rhs_dft     = pvda_glwe_dft_new(module, params_glwe);
	PvdaGlweDft* sum_computed_dft = pvda_glwe_dft_new(module, params_glwe);

	PvdaGlwe* glwe_lhs     = pvda_glwe_new(module, params_glwe);
	PvdaGlwe* glwe_rhs     = pvda_glwe_new(module, params_glwe);
	PvdaGlwe* sum_computed = pvda_glwe_new(module, params_glwe);

	// Draws uniformly the bivGLWE ciphertexts glwe_lhs_dft and glwe_rhs_dft in the DFT domain
	PVDA_ASSERT(pvda_biv_dft_sample_uniform_pow2(module, pvda_test_rng(), glwe_lhs_dft->dft, n_limbs,
	                                             params_glwe->log2_base - 1) == 0);
	PVDA_ASSERT(pvda_biv_dft_sample_uniform_pow2(module, pvda_test_rng(), glwe_rhs_dft->dft, n_limbs,
	                                             params_glwe->log2_base - 1) == 0);

	// Computes glwe_lhs_dft + glwe_rhs_dft
	PVDA_ASSERT(pvda_glwe_dft_add(module, sum_computed_dft, glwe_lhs_dft, glwe_rhs_dft) == 0);

	// Bring everything back to coeffs
	PVDA_ASSERT(pvda_glwe_dft_to_coef(module, &glwe_lhs->v, glwe_lhs_dft) == 0);
	PVDA_ASSERT(pvda_glwe_dft_to_coef(module, &glwe_rhs->v, glwe_rhs_dft) == 0);
	PVDA_ASSERT(pvda_glwe_dft_to_coef(module, &sum_computed->v, sum_computed_dft) == 0);

	// Asserts sum_computed_dft = glwe_lhs_dft + glwe_rhs_dft
	const int64_t* sum = pvda_test_glwe_coefs(&sum_computed->v);
	const int64_t* lhs = pvda_test_glwe_coefs(&glwe_lhs->v);
	const int64_t* rhs = pvda_test_glwe_coefs(&glwe_rhs->v);
	for (uint64_t p = 0; p < (params_glwe->nb_limbs * params_glwe->nn); p++)
		PVDA_ASSERT(PVDA_EQ(i64, sum[p], lhs[p] + rhs[p]));

	pvda_glwe_free(glwe_lhs);
	pvda_glwe_free(glwe_rhs);
	pvda_glwe_free(sum_computed);
	pvda_glwe_dft_free(glwe_lhs_dft);
	pvda_glwe_dft_free(glwe_rhs_dft);
	pvda_glwe_dft_free(sum_computed_dft);

	DELETE_PVDA_PARAMS_GLWE;
}

/**
 * @brief Tests whether glwe_dft_mult_const multiply a bivGLWE ciphertext by a ZnX polynomial.
 */
static void check_dft_mul_poly(PvdaTstParams* param)
{
	INIT_PVDA_PARAMS_GLWE(param);

	PvdaGlweDft* prod_computed_dft = pvda_glwe_dft_new(module, params_glwe);
	PvdaGlwe* prod                 = pvda_glwe_new(module, params_glwe);
	PvdaGlweDft* glwe_dft          = pvda_glwe_dft_new(module, params_glwe);
	PvdaGlwe* glwe_ct              = pvda_glwe_new(module, params_glwe);
	PvdaZnx* u                     = pvda_znx_new(params_glwe->nn);
	PvdaZnxPrep* u_prep            = pvda_znx_prep_new(module);

	//! Draws input variables
	// Draws uniformly the bivGLWE ciphertext in the DFT domain
	pvda_biv_dft_sample_uniform_pow2(module, pvda_test_rng(), glwe_dft->dft, params_glwe->nb_limbs,
	                                 params_glwe->log2_base - 1);

	// Draws uniformly
	pvda_znx_sample_uniform_pow2(pvda_test_rng(), u, params_glwe->log2_base - 1);

	//! Computation with functions
	// Computes glwe_dft's vec out of the DFT domain
	PvdaBivView glwe_flattened = pvda_glwe_get_biv(&glwe_ct->v);
	pvdai_biv_dft_to_coef(module, &glwe_flattened, glwe_dft->dft, params_glwe->nb_limbs, NULL);

	// Computes u in the DFT domain
	pvda_znx_coef_to_prep(module, u_prep, u);

	// Computes DFT(u * glwe)
	pvda_glwe_dft_mul_poly(module, prod_computed_dft, glwe_dft, u_prep);

	// Computes prod_computed_dft's vec out of the DFT domain
	PvdaBivView prod_flattened = pvda_glwe_get_biv(&prod->v);
	pvdai_biv_dft_to_coef(module, &prod_flattened, prod_computed_dft->dft, params_glwe->nb_limbs, NULL);

	// Asserts prod_computed_dft = DFT(u * glwe), ie that prod_computed_vec = u * glwe
	assert_products(module, prod, u, glwe_ct);

	// Clean up
	pvda_znx_free(u);
	pvda_znx_prep_free(module, u_prep);
	pvda_glwe_free(glwe_ct);
	pvda_glwe_free(prod);
	pvda_glwe_dft_free(glwe_dft);
	pvda_glwe_dft_free(prod_computed_dft);

	DELETE_PVDA_PARAMS_GLWE;
}

PVDA_TEST_P(glwe_dft_mult_const, without_normalization, PvdaTstParams, default_params_fn) { check_dft_mul_poly(param); }

PVDA_TEST_P(glwe_dft_mult_const, full_scale, PvdaTstParams, full_scale_params_fn) { check_dft_mul_poly(param); }
