
#include <stdint.h>

#include "adapter/backend_internal.h"
#include "core/glwe/glwe_ciphertext.h"
#include "glwe_arithmetic.h"
#include "glwe_params.h"
#include "pvda/poly/sample.h"
#include "pvda/poly/univ.h"
#include "pvda_test.h"
#include "test_utils.h"

#define NLIMBSBASE (params_glwe->k * glwe_params_l_a(params_glwe) + glwe_params_l_b(params_glwe))
//! COMMON PART (begin)

/**
 * @brief Tests whether glwe_size computes the right size of a bivGLWE ciphertext.
 */
PVDA_TEST_P(glwe_params_n_limbs, basic, PvdaTstParams, default_params_fn)
{
	INIT_PVDA_PARAMS_GLWE(param);

	PVDA_ASSERT(PVDA_EQ(i64, glwe_params_n_limbs(params_glwe), NLIMBSBASE));

	DELETE_PVDA_PARAMS_GLWE;
}

/**
 * @brief Tests whether glwe_bytes computes the right number of bytes in a bivGLWE ciphertext.
 */
PVDA_TEST_P(glwe_bytes, basic, PvdaTstParams, default_params_fn)
{
	INIT_PVDA_PARAMS_GLWE(param);

	PVDA_ASSERT(PVDA_EQ(i64, glwe_params_bytes(params_glwe), NLIMBSBASE * params_glwe->nn * sizeof(int64_t)));

	DELETE_PVDA_PARAMS_GLWE;
}

//! bivGLWE PART (begin)

/**
 * @brief Tests whether glwe_bytes computes the right number of coefficient in a bivGLWE ciphertext.
 */
PVDA_TEST_P(glwe_coef_number, basic, PvdaTstParams, default_params_fn)
{
	INIT_PVDA_PARAMS_GLWE(param);

	// Asserts glwe_coef_number returns NLIMBSBASE * params_glwe->nn
	PVDA_ASSERT(PVDA_EQ(i64, glwe_coef_number(params_glwe), NLIMBSBASE * params_glwe->nn));

	// Clean up
	DELETE_PVDA_PARAMS_GLWE;
}

/**
 * @brief Tests whether new_glwe returns a non-NULL pointer.
 */
PVDA_TEST_P(new_glwe, basic, PvdaTstParams, default_params_fn)
{
	// Parameters
	INIT_PVDA_PARAMS_GLWE(param);
	GLWECiphertext* glwe = new_glwe(params_glwe);

	// Asserts new_glwe allocates a non-NULL glwe
	PVDA_ASSERT(PVDA_EQ(int, (glwe != NULL) && (glwe->vec != NULL), 1));

	// Clean up
	delete_glwe(glwe);

	DELETE_PVDA_PARAMS_GLWE;
}

/**
 * @brief Tests whether glwe_add adds two bivGLWE ciphertexts.
 *
 */
PVDA_TEST_P(glwe_add, basic, PvdaTstParams, default_params_fn)
{
	INIT_PVDA_PARAMS_GLWE(param);

	// Variables
	GLWECiphertext* glwe_lhs     = new_glwe(params_glwe);
	GLWECiphertext* glwe_rhs     = new_glwe(params_glwe);
	GLWECiphertext* sum_computed = new_glwe(params_glwe);

	// Draws in Zn[X] the bivGLWE's bivariate elements
	pvda_biv_sample_uniform_pow2(module, pvdai_backend_get_rng(module),
	                             &(PvdaBivView){.nn        = params_glwe->nn,
	                                            .nb_limbs  = glwe_params_n_limbs(params_glwe),
	                                            .log2_base = params_glwe->kappa,
	                                            .stride    = (int64_t)params_glwe->nn,
	                                            .ptr       = glwe_lhs->vec},
	                             params_glwe->kappa - 1);
	pvda_biv_sample_uniform_pow2(module, pvdai_backend_get_rng(module),
	                             &(PvdaBivView){.nn        = params_glwe->nn,
	                                            .nb_limbs  = glwe_params_n_limbs(params_glwe),
	                                            .log2_base = params_glwe->kappa,
	                                            .stride    = (int64_t)params_glwe->nn,
	                                            .ptr       = glwe_rhs->vec},
	                             params_glwe->kappa - 1);

	// Computes glwe_lhs + glwe_rhs
	glwe_add(module, sum_computed, glwe_lhs, glwe_rhs);

	// Asserts sum_computed = glwe_lhs + glwe_rhs
	for (uint64_t t = 0; t < glwe_coef_number(params_glwe); t++)
		PVDA_ASSERT(PVDA_EQ(i64, sum_computed->vec[t], glwe_lhs->vec[t] + glwe_rhs->vec[t]));

	// Clean up
	delete_glwe(glwe_lhs);
	delete_glwe(glwe_rhs);
	delete_glwe(sum_computed);

	DELETE_PVDA_PARAMS_GLWE;
}

/**
 * @brief Tests whether copy_glwe works for equally sized glwes
 *
 */
PVDA_TEST_P(copy_glwe, basic, PvdaTstParams, default_params_fn)
{
	INIT_PVDA_PARAMS_GLWE(param);

	GLWECiphertext* glwe_dst = new_glwe(params_glwe);
	GLWECiphertext* glwe_src = new_glwe(params_glwe);

	// Fills the source glwe glwe_src with random data
	pvda_biv_sample_uniform_pow2(module, pvdai_backend_get_rng(module),
	                             &(PvdaBivView){.nn        = params_glwe->nn,
	                                            .nb_limbs  = glwe_params_n_limbs(params_glwe),
	                                            .log2_base = params_glwe->kappa,
	                                            .stride    = (int64_t)params_glwe->nn,
	                                            .ptr       = glwe_dst->vec},
	                             params_glwe->kappa - 1);

	// Copies glwe_src to glwe_dst
	glwe_copy(glwe_dst, glwe_src);

	// Checks that glwe_dst is equal to glwe_src
	for (uint64_t t = 0; t < glwe_coef_number(params_glwe); t++)
		PVDA_ASSERT(PVDA_EQ(i64, glwe_dst->vec[t], glwe_src->vec[t]));

	delete_glwe(glwe_dst);
	delete_glwe(glwe_src);

	DELETE_PVDA_PARAMS_GLWE;
}

/**
 * @brief Tests whether copy_glwe works for a source larger than the destination
 *
 */
PVDA_TEST_P(copy_glwe, src_gt_dst, PvdaTstParams, default_params_fn)
{
	INIT_PVDA_PARAMS_GLWE(param);

	GLWECiphertext* glwe_src = new_glwe(params_glwe);
	// One limb less for every polynomial (keeps a supported layout: l_b in {l_a - 1, l_a})
	GLWEParams* dst_params = new_glwe_params(
	    param->nn, param->k, param->kappa, param->ciphertext_nb_limbs - (param->k + 1), 0, NOISE_UNIFORM_POWER_OF_TWO);
	PVDA_ASSERT((dst_params) != NULL);
	GLWECiphertext* glwe_dst = new_glwe(dst_params);

	// Fills the source glwe glwe_src with random data
	pvda_biv_sample_uniform_pow2(module, pvdai_backend_get_rng(module),
	                             &(PvdaBivView){.nn        = params_glwe->nn,
	                                            .nb_limbs  = glwe_params_n_limbs(params_glwe),
	                                            .log2_base = params_glwe->kappa,
	                                            .stride    = (int64_t)params_glwe->nn,
	                                            .ptr       = glwe_src->vec},
	                             params_glwe->kappa - 1);

	// Copies glwe_src to glwe_dst
	glwe_copy(glwe_dst, glwe_src);

	// Checks that glwe_dst is equal to glwe_src up to glwe_dst precision
	for (uint64_t t = 0; t < glwe_coef_number(dst_params); t++)
		PVDA_ASSERT(PVDA_EQ(i64, glwe_dst->vec[t], glwe_src->vec[t]));

	delete_glwe(glwe_dst);
	delete_glwe(glwe_src);

	delete_glwe_params(dst_params);

	DELETE_PVDA_PARAMS_GLWE;
}

/**
 * @brief Tests whether copy_glwe works for a source smaller than the destination
 *
 */
PVDA_TEST_P(copy_glwe, src_lt_dst, PvdaTstParams, default_params_fn)
{
	INIT_PVDA_PARAMS_GLWE(param);

	GLWECiphertext* glwe_src = new_glwe(params_glwe);
	GLWEParams* dst_params = new_glwe_params(param->nn, param->k, param->kappa,
	                                         param->ciphertext_nb_limbs + param->k + 1, 0, NOISE_UNIFORM_POWER_OF_TWO);
	GLWECiphertext* glwe_dst = new_glwe(dst_params);

	// Fills the source glwe glwe_src with random data
	pvda_biv_sample_uniform_pow2(module, pvdai_backend_get_rng(module),
	                             &(PvdaBivView){.nn        = params_glwe->nn,
	                                            .nb_limbs  = glwe_params_n_limbs(params_glwe),
	                                            .log2_base = params_glwe->kappa,
	                                            .stride    = (int64_t)params_glwe->nn,
	                                            .ptr       = glwe_src->vec},
	                             params_glwe->kappa - 1);

	// Copies glwe_src to glwe_dst
	glwe_copy(glwe_dst, glwe_src);
	uint64_t t;
	// Checks that the beginning (up to glwe_src precision) of glwe_dst is equal to glwe_src
	for (t = 0; t < glwe_coef_number(params_glwe); t++) PVDA_ASSERT(PVDA_EQ(i64, glwe_dst->vec[t], glwe_src->vec[t]));
	// Checks that the remaining elements of glwe_dst are 0
	for (; t < glwe_coef_number(dst_params); t++) PVDA_ASSERT(PVDA_EQ(i64, glwe_dst->vec[t], 0));

	delete_glwe(glwe_dst);
	delete_glwe(glwe_src);

	delete_glwe_params(dst_params);

	DELETE_PVDA_PARAMS_GLWE;
}

/**
 * @brief Tests whether glwe_sub subtracts two bivGLWE ciphertexts.
 *
 */
PVDA_TEST_P(glwe_sub, basic, PvdaTstParams, default_params_fn)
{
	INIT_PVDA_PARAMS_GLWE(param);

	// Variables
	GLWECiphertext* glwe_lhs     = new_glwe(params_glwe);
	GLWECiphertext* glwe_rhs     = new_glwe(params_glwe);
	GLWECiphertext* sub_observed = new_glwe(params_glwe);

	// Draws in Zn[X] the bivGLWE's bivariate elements
	pvda_biv_sample_uniform_pow2(module, pvdai_backend_get_rng(module),
	                             &(PvdaBivView){.nn        = params_glwe->nn,
	                                            .nb_limbs  = glwe_params_n_limbs(params_glwe),
	                                            .log2_base = params_glwe->kappa,
	                                            .stride    = (int64_t)params_glwe->nn,
	                                            .ptr       = glwe_lhs->vec},
	                             params_glwe->kappa - 1);
	pvda_biv_sample_uniform_pow2(module, pvdai_backend_get_rng(module),
	                             &(PvdaBivView){.nn        = params_glwe->nn,
	                                            .nb_limbs  = glwe_params_n_limbs(params_glwe),
	                                            .log2_base = params_glwe->kappa,
	                                            .stride    = (int64_t)params_glwe->nn,
	                                            .ptr       = glwe_rhs->vec},
	                             params_glwe->kappa - 1);

	// Computes glwe_lhs - glwe_rhs
	glwe_sub(module, sub_observed, glwe_lhs, glwe_rhs);

	// Asserts sum_computed = glwe_lhs - glwe_rhs
	for (uint64_t t = 0; t < glwe_coef_number(params_glwe); t++)
		PVDA_ASSERT(PVDA_EQ(i64, sub_observed->vec[t], glwe_lhs->vec[t] - glwe_rhs->vec[t]));

	// Clean up
	delete_glwe(glwe_lhs);
	delete_glwe(glwe_rhs);
	delete_glwe(sub_observed);

	DELETE_PVDA_PARAMS_GLWE;
}

/**
 * @brief Tests whether glwe_mult_const multiply a bivGLWE ciphertext by a ZnX polynomial.
 */
PVDA_TEST_P(glwe_mult_const, without_normalization, PvdaTstParams, default_params_fn)
{
	INIT_PVDA_PARAMS_GLWE(param);

	// Variables
	GLWECiphertext* prod_computed = new_glwe(params_glwe);
	GLWECiphertext* glwe          = new_glwe(params_glwe);
	PvdaZnx* u                    = pvda_znx_new(params_glwe->nn);
	PvdaZnxPrep* u_prep           = pvda_znx_prep_new(module);
	PvdaZnx* prod_expected        = pvda_znx_new(params_glwe->nn);

	// Draws uniformly the bivGLWE ciphertext and the ZnX polynomial
	pvda_biv_sample_uniform_pow2(module, pvdai_backend_get_rng(module),
	                             &(PvdaBivView){.nn        = params_glwe->nn,
	                                            .nb_limbs  = glwe_params_n_limbs(params_glwe),
	                                            .log2_base = params_glwe->kappa,
	                                            .stride    = (int64_t)params_glwe->nn,
	                                            .ptr       = glwe->vec},
	                             params_glwe->kappa - 1);

	// Draws in Zn[X] the polynomial u
	pvda_znx_sample_uniform_pow2(pvdai_backend_get_rng(module), u, params_glwe->kappa - 1);

	// Computes u in the DFT domain
	pvda_znx_coef_to_prep(module, u_prep, u);

	// Computes u * glwe
	glwe_mult_const(module, prod_computed, u_prep, glwe);

	// Asserts prod_computed = u * glwe
	for (uint64_t ij = 0; ij < glwe_params_n_limbs(params_glwe); ++ij)
	{
		uint64_t j = (ij % (params_glwe->k + 1));
		uint64_t i = ij / (params_glwe->k + 1) + 1;
		PvdaZnx* glwe_ij =
		    &(PvdaZnx){.nn  = params_glwe->nn,
			           .ptr = glwe->vec + (i - 1) * (params_glwe->k + 1) * params_glwe->nn + j * params_glwe->nn};
		pvdai_znx_mul(module, prod_expected, u, glwe_ij, NULL);
		for (uint64_t p = 0; p < params_glwe->nn; p++)
		{
			PVDA_ASSERT(PVDA_EQ(
			    i64, prod_computed->vec[(i - 1) * (params_glwe->k + 1) * params_glwe->nn + j * params_glwe->nn + p],
			    prod_expected->ptr[p]));
		}
	}

	// Clean up
	pvda_znx_free(u);
	pvda_znx_prep_free(module, u_prep);
	delete_glwe(glwe);
	delete_glwe(prod_computed);
	pvda_znx_free(prod_expected);

	DELETE_PVDA_PARAMS_GLWE;
}

//! bivGLWE IN DFT PART (begin)

/**
 * @brief Tests whether new_glwe_dft returns a non-NULL pointer.
 */
PVDA_TEST_P(new_glwe_dft, basic, PvdaTstParams, default_params_fn)
{
	INIT_PVDA_PARAMS_GLWE(param);

	GLWECiphertextDFT* glwe = new_glwe_dft(module, params_glwe);
	// Asserts that the glwe is not null and its internal vector is also not null
	PVDA_ASSERT(PVDA_EQ(int, (glwe != NULL) && (glwe->vec != NULL), 1));

	delete_glwe_dft(glwe);

	DELETE_PVDA_PARAMS_GLWE;
}

PVDA_TEST_P(glwe_dft_add, basic, PvdaTstParams, default_params_fn)
{
	INIT_PVDA_PARAMS_GLWE(param);

	uint64_t n_limbs = glwe_params_n_limbs(params_glwe);

	GLWECiphertextDFT* glwe_lhs_dft     = new_glwe_dft(module, params_glwe);
	GLWECiphertextDFT* glwe_rhs_dft     = new_glwe_dft(module, params_glwe);
	GLWECiphertextDFT* sum_computed_dft = new_glwe_dft(module, params_glwe);

	GLWECiphertext* glwe_lhs     = new_glwe(params_glwe);
	GLWECiphertext* glwe_rhs     = new_glwe(params_glwe);
	GLWECiphertext* sum_computed = new_glwe(params_glwe);

	// Draws uniformly the bivGLWE ciphertexts glwe_lhs_dft and glwe_rhs_dft in the DFT domain
	PVDA_ASSERT(pvda_biv_dft_sample_uniform_pow2(module, pvdai_backend_get_rng(module), glwe_lhs_dft->vec, n_limbs,
	                                             params_glwe->kappa - 1) == 0);
	PVDA_ASSERT(pvda_biv_dft_sample_uniform_pow2(module, pvdai_backend_get_rng(module), glwe_rhs_dft->vec, n_limbs,
	                                             params_glwe->kappa - 1) == 0);

	// Computes glwe_lhs_dft + glwe_rhs_dft
	PVDA_ASSERT(glwe_dft_add(module, sum_computed_dft, glwe_lhs_dft, glwe_rhs_dft) == 0);

	// Bring everything back to coeffs
	PVDA_ASSERT(glwe_dft_to_coef(module, glwe_lhs, glwe_lhs_dft) == 0);
	PVDA_ASSERT(glwe_dft_to_coef(module, glwe_rhs, glwe_rhs_dft) == 0);
	PVDA_ASSERT(glwe_dft_to_coef(module, sum_computed, sum_computed_dft) == 0);

	// Asserts sum_computed_dft = glwe_lhs_dft + glwe_rhs_dft
	for (uint64_t p = 0; p < glwe_coef_number(params_glwe); p++)
		PVDA_ASSERT(PVDA_EQ(i64, sum_computed->vec[p], glwe_lhs->vec[p] + glwe_rhs->vec[p]));

	delete_glwe(glwe_lhs);
	delete_glwe(glwe_rhs);
	delete_glwe(sum_computed);
	delete_glwe_dft(glwe_lhs_dft);
	delete_glwe_dft(glwe_rhs_dft);
	delete_glwe_dft(sum_computed_dft);

	DELETE_PVDA_PARAMS_GLWE;
}

/**
 * @brief Tests whether glwe_dft_mult_const multiply a bivGLWE ciphertext by a ZnX polynomial.
 */
PVDA_TEST_P(glwe_dft_mult_const, without_normalization, PvdaTstParams, default_params_fn)
{
	INIT_PVDA_PARAMS_GLWE(param);

	GLWECiphertextDFT* prod_computed_dft = new_glwe_dft(module, params_glwe);
	GLWECiphertext* prod                 = new_glwe(params_glwe);
	GLWECiphertextDFT* glwe_dft          = new_glwe_dft(module, params_glwe);
	GLWECiphertext* glwe_ct              = new_glwe(params_glwe);
	PvdaZnx* u                           = pvda_znx_new(params_glwe->nn);
	PvdaZnxPrep* u_prep                  = pvda_znx_prep_new(module);
	PvdaZnx* prod_expected               = pvda_znx_new(params_glwe->nn);

	uint64_t nn = params_glwe->nn;

	//! Draws input variables
	// Draws uniformly the bivGLWE ciphertext in the DFT domain
	pvda_biv_dft_sample_uniform_pow2(module, pvdai_backend_get_rng(module), glwe_dft->vec,
	                                 glwe_params_n_limbs(params_glwe), params_glwe->kappa - 1);

	// Draws uniformly
	pvda_znx_sample_uniform_pow2(pvdai_backend_get_rng(module), u, params_glwe->kappa - 1);

	//! Computation with functions
	// Computes glwe_dft's vec out of the DFT domain
	PvdaBivView glwe_flattened = glwe_as_biv(glwe_ct);
	pvdai_biv_dft_to_coef(module, &glwe_flattened, glwe_dft->vec, glwe_params_n_limbs(params_glwe), NULL);

	// Computes u in the DFT domain
	pvda_znx_coef_to_prep(module, u_prep, u);

	// Computes DFT(u * glwe)
	glwe_dft_mult_const(module, prod_computed_dft, u_prep, glwe_dft);

	// Computes prod_computed_dft's vec out of the DFT domain
	PvdaBivView prod_flattened = glwe_as_biv(prod);
	pvdai_biv_dft_to_coef(module, &prod_flattened, prod_computed_dft->vec, glwe_params_n_limbs(params_glwe), NULL);

	// Asserts prod_computed_dft = DFT(u * glwe), ie that prod_computed_vec = u * glwe
	for (uint64_t ij = 0; ij < glwe_params_n_limbs(params_glwe); ++ij)
	{
		uint64_t j       = (ij % (params_glwe->k + 1));
		uint64_t i       = ij / (params_glwe->k + 1) + 1;
		PvdaZnx* glwe_ij = &(PvdaZnx){.nn = nn, .ptr = glwe_ct->vec + (i - 1) * (params_glwe->k + 1) * nn + j * nn};
		pvdai_znx_mul(module, prod_expected, u, glwe_ij, NULL);
		for (uint64_t p = 0; p < params_glwe->nn; p++)
		{
			PVDA_ASSERT(PVDA_EQ(i64,
			                    prod->vec[(i - 1) * (params_glwe->k + 1) * params_glwe->nn + j * params_glwe->nn + p],
			                    prod_expected->ptr[p]));
		}
	}

	// Clean up
	pvda_znx_free(u);
	pvda_znx_prep_free(module, u_prep);
	delete_glwe(glwe_ct);
	delete_glwe(prod);
	pvda_znx_free(prod_expected);
	delete_glwe_dft(glwe_dft);
	delete_glwe_dft(prod_computed_dft);

	DELETE_PVDA_PARAMS_GLWE;
}
