#include <inttypes.h>
#include <stdint.h>

#include "adapter/backend_internal.h"
#include "ggsw_arithmetic.h"
#include "ggsw_ciphertext.h"
#include "ggsw_params.h"
#include "glwe_params.h"
#include "pvda/poly/sample.h"
#include "pvda/poly/univ.h"
#include "pvda_test.h"
#include "test_utils.h"

#define NLIMBSBASE       (params_glwe->k * glwe_params_l_a(params_glwe) + glwe_params_l_b(params_glwe))
#define NLIMBS_TILDEBASE (params_glwe->k * ggsw_params_l_tilde_a(params_ggsw) + ggsw_params_l_tilde_b(params_ggsw))

//! COMMON PART (begin)

// Test ggsw_size
PVDA_TEST_P(ggsw_size, basic, PvdaTstParams, default_params_fn)
{
	INIT_PVDA_PARAMS_GGSW(param);

	// Asserts ggsw_size returns NLIMBS_TILDEBASE * NLIMBSBASE
	PVDA_ASSERT(PVDA_EQ(i64, ggsw_total_n_glwe_limbs(params_ggsw), NLIMBS_TILDEBASE * NLIMBSBASE));

	DELETE_PVDA_PARAMS_GGSW;
}

// Test ggsw_bytes
PVDA_TEST_P(ggsw_bytes, basic, PvdaTstParams, default_params_fn)
{
	INIT_PVDA_PARAMS_GGSW(param);

	// Asserts ggsw_bytes returns NLIMBS_TILDEBASE * NLIMBSBASE * params_glwe->nn * sizeof(int64_t)
	PVDA_ASSERT(
	    PVDA_EQ(i64, ggsw_bytes(params_ggsw), NLIMBS_TILDEBASE * NLIMBSBASE * params_glwe->nn * sizeof(int64_t)));

	DELETE_PVDA_PARAMS_GGSW;
}

//! bivGGSW Part (begin)

// Test ggsw_coef_number
PVDA_TEST_P(ggsw_coef_number, basic, PvdaTstParams, default_params_fn)
{
	INIT_PVDA_PARAMS_GGSW(param);

	// Asserts ggsw_coeff_number returns NLIMBS_TILDEBASE * NLIMBSBASE * params_glwe->nn
	PVDA_ASSERT(PVDA_EQ(i64, ggsw_coef_number(params_ggsw), NLIMBS_TILDEBASE * NLIMBSBASE * params_glwe->nn));

	DELETE_PVDA_PARAMS_GGSW;
}

// Test new_ggsw
PVDA_TEST_P(new_ggsw, basic, PvdaTstParams, default_params_fn)
{
	INIT_PVDA_PARAMS_GGSW(param);

	// Variables
	GGSWCiphertext* ggsw = new_ggsw(params_ggsw);

	// Asserts new_ggsw worked
	PVDA_ASSERT(PVDA_EQ(int, ggsw->mat != NULL, 1));
	PVDA_ASSERT(PVDA_EQ(int, ggsw->params != NULL, 1));

	// Clean up
	delete_ggsw(ggsw);

	DELETE_PVDA_PARAMS_GGSW;
}

// Test ggsw_Sj_Yti
PVDA_TEST_P(ggsw_Sj_Yti, basic, PvdaTstParams, default_params_fn)
{
	INIT_PVDA_PARAMS_GGSW(param);

	// Variables
	GGSWCiphertext* ggsw = new_ggsw(params_ggsw);

	// asserts ggsw_Sj_Yti returns the right pointer
	for (uint64_t ij = 0; ij < ggsw_num_rows(params_ggsw); ++ij)
	{
		uint64_t j         = (ij % (params_ggsw->k_tilde + 1));
		uint64_t i         = ij / (params_ggsw->k_tilde + 1) + 1;
		int64_t* ct_mat_ij = ggsw_glwe_view(ggsw, j, i).vec;

		// Modify the two firsts coefficients of biGLWE(-m * sk_j / 2^{kappa_tilde * i}).
		ct_mat_ij[0] = 1;
		ct_mat_ij[1] = 2;

		PVDA_ASSERT(PVDA_EQ(
		    i64,
		    ggsw->mat[(i - 1) * (params_glwe->k + 1) * NLIMBSBASE * params_glwe->nn + j * NLIMBSBASE * params_glwe->nn],
		    1));
		PVDA_ASSERT(PVDA_EQ(i64,
		                    ggsw->mat[(i - 1) * (params_glwe->k + 1) * NLIMBSBASE * params_glwe->nn +
		                              j * NLIMBSBASE * params_glwe->nn + 1],
		                    2));
	}

	// Clean up
	delete_ggsw(ggsw);

	DELETE_PVDA_PARAMS_GGSW;
}

// Test ggsw_normalize
PVDA_TEST_P(ggsw_normalize, basic, PvdaTstParams, default_params_fn)
{
	INIT_PVDA_PARAMS_GGSW(param);

	GGSWCiphertext* ggsw = new_ggsw(params_ggsw);
	GGSWCiphertext* res  = new_ggsw(params_ggsw);

	// Normalize the ggsw ciphertext
	int status = ggsw_normalize(module, res, ggsw);

	// Asserts ggsw_normalize succeed
	PVDA_ASSERT_MSG(PVDA_EQ(int, status, 0), "ggsw_normalize failed");

	// Clean up
	delete_ggsw(ggsw);
	delete_ggsw(res);

	DELETE_PVDA_PARAMS_GGSW;
}

PVDA_TEST_P(ggsw_add, basic, PvdaTstParams, default_params_fn)
{
	INIT_PVDA_PARAMS_GGSW(param);

	// Variables
	GGSWCiphertext* ggsw_lhs     = new_ggsw(params_ggsw);
	GGSWCiphertext* ggsw_rhs     = new_ggsw(params_ggsw);
	GGSWCiphertext* sum_computed = new_ggsw(params_ggsw);

	// Draws uniformly the bivGGSW ciphertexts
	pvda_biv_sample_uniform_pow2(module, pvdai_backend_get_rng(module),
	                             &(PvdaBivView){.nn        = params_glwe->nn,
	                                            .nb_limbs  = ggsw_total_n_glwe_limbs(params_ggsw),
	                                            .log2_base = params_glwe->kappa,
	                                            .stride    = (int64_t)params_glwe->nn,
	                                            .ptr       = ggsw_lhs->mat},
	                             params_glwe->kappa - 1);
	pvda_biv_sample_uniform_pow2(module, pvdai_backend_get_rng(module),
	                             &(PvdaBivView){.nn        = params_glwe->nn,
	                                            .nb_limbs  = ggsw_total_n_glwe_limbs(params_ggsw),
	                                            .log2_base = params_glwe->kappa,
	                                            .stride    = (int64_t)params_glwe->nn,
	                                            .ptr       = ggsw_rhs->mat},
	                             params_glwe->kappa - 1);

	// Computes ggsw_lhs + ggsw_rhs
	ggsw_add(module, sum_computed, ggsw_lhs, ggsw_rhs);

	uint64_t nb_rows = ggsw_num_rows(sum_computed->params);
	uint64_t nb_cols = glwe_params_n_limbs(sum_computed->params->params_glwe);
	uint64_t N       = sum_computed->params->params_glwe->nn;

	// Asserts sum_computed = ggsw_lhs + ggsw_rhs
	for (uint64_t idx = 0; idx < N * nb_cols * nb_rows; ++idx)
		PVDA_ASSERT_MSG(
		    PVDA_EQ(i64, sum_computed->mat[idx], ggsw_lhs->mat[idx] + ggsw_rhs->mat[idx]),
		    "add_biv_ggsw mismatch at index %" PRIu64 ": %" PRId64 " + %" PRId64 " = %" PRId64 ", got %" PRId64, idx,
		    ggsw_lhs->mat[idx], ggsw_rhs->mat[idx], ggsw_lhs->mat[idx] + ggsw_rhs->mat[idx], sum_computed->mat[idx]);

	// Clean up
	delete_ggsw(ggsw_lhs);
	delete_ggsw(ggsw_rhs);
	delete_ggsw(sum_computed);

	DELETE_PVDA_PARAMS_GGSW;
}

PVDA_TEST_P(ggsw_mult_const, without_normalization, PvdaTstParams, default_params_fn)
{
	INIT_PVDA_PARAMS_GGSW(param);

	// Variables
	PvdaZnx* u                       = pvda_znx_new(params_glwe->nn);
	PvdaZnxPrep* u_prep              = pvda_znx_prep_new(module);
	GGSWCiphertext* ggsw             = new_ggsw(params_ggsw);
	GGSWCiphertext* product_computed = new_ggsw(params_ggsw);
	PvdaZnx* prod_expected           = pvda_znx_new(params_glwe->nn);

	// Draws uniformly the Zn[X] constant
	pvda_znx_sample_uniform_pow2(pvdai_backend_get_rng(module), u, params_glwe->kappa - 1);

	// Draws uniformly the bivGGSW ciphertext
	pvda_biv_sample_uniform_pow2(module, pvdai_backend_get_rng(module),
	                             &(PvdaBivView){.nn        = params_glwe->nn,
	                                            .nb_limbs  = ggsw_total_n_glwe_limbs(params_ggsw),
	                                            .log2_base = params_glwe->kappa,
	                                            .stride    = (int64_t)params_glwe->nn,
	                                            .ptr       = ggsw->mat},
	                             params_glwe->kappa - 1);

	// Computes u in the DFT domain
	pvda_znx_coef_to_prep(module, u_prep, u);

	// Computes u * ggsw
	ggsw_mult_const(module, product_computed, ggsw, u_prep);

	// Asserts product_computed = u * ggsw
	for (uint64_t iijj = 0; iijj < ggsw_num_rows(params_ggsw); ++iijj)
	{
		uint64_t jj            = (iijj % (params_ggsw->k_tilde + 1));
		uint64_t ii            = iijj / (params_ggsw->k_tilde + 1) + 1;
		int64_t* ct_mat_ii_jj  = ggsw_glwe_view(ggsw, jj, ii).vec;
		int64_t* res_mat_ii_jj = ggsw_glwe_view(product_computed, jj, ii).vec;
		for (uint64_t ij = 0; ij < glwe_params_n_limbs(params_glwe); ++ij)
		{
			uint64_t j     = (ij % (params_glwe->k + 1));
			uint64_t i     = ij / (params_glwe->k + 1) + 1;
			PvdaZnx* ct_ij = &(PvdaZnx){
			    .nn  = params_glwe->nn,
			    .ptr = ct_mat_ii_jj + (i - 1) * (params_glwe->k + 1) * params_glwe->nn + j * params_glwe->nn};
			pvdai_znx_mul(module, prod_expected, u, ct_ij, NULL);
			for (uint64_t p = 0; p < params_glwe->nn; p++)
			{
				PVDA_ASSERT(PVDA_EQ(
				    i64, res_mat_ii_jj[(i - 1) * (params_glwe->k + 1) * params_glwe->nn + j * params_glwe->nn + p],
				    prod_expected->ptr[p]));
			}
		}
	}

	// Clean up
	pvda_znx_free(u);
	pvda_znx_free(prod_expected);
	pvda_znx_prep_free(module, u_prep);
	delete_ggsw(ggsw);
	delete_ggsw(product_computed);

	DELETE_PVDA_PARAMS_GGSW;
}

//! bivGGSW IN DFT SPACE Part (begin)

// Test new_ggsw
PVDA_TEST_P(new_ggsw_dft, basic, PvdaTstParams, default_params_fn)
{
	INIT_PVDA_PARAMS_GGSW(param);

	// Variables
	GGSWCiphertextPrep* ggsw_prep = new_ggsw_prep(module, params_ggsw);

	// Asserts new_ggsw_dft worked
	PVDA_ASSERT(PVDA_EQ(int, ggsw_prep->mat != NULL, 1));
	PVDA_ASSERT(PVDA_EQ(int, ggsw_prep->params != NULL, 1));

	// Clean up
	delete_ggsw_prep(ggsw_prep);

	DELETE_PVDA_PARAMS_GGSW;
}
