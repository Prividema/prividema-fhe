#include "ggsw_arithmetic.h"

#include <assert.h>
#include <stdint.h>
#include <stdlib.h>
#include <string.h>

#include "backend_arithmetic.h"
#include "bivariate_polynomial.h"
#include "ggsw_ciphertext.h"
#include "ggsw_params.h"
#include "glwe_arithmetic.h"
#include "glwe_ciphertext.h"
#include "glwe_key.h"
#include "glwe_params.h"
#include "glwegadget_arithmetic.h"
#include "univariate_polynomial.h"
#include "random_polynomial.h"
#include "utils.h"

// bivGGSW PART (begin)

int ggsw_normalize(const PvdaBackend* module, GGSWCiphertext* res, const GGSWCiphertext* ggsw)
{
	int status                    = -1;
	const GGSWParams* params_ggsw = res->params;

	// Normalization of the bivGGSW ciphertext
	for (uint64_t limb_i = 0; limb_i < ggsw_num_rows(params_ggsw); ++limb_i)
	{
		uint64_t i = limb_i / (params_ggsw->k_tilde + 1) + 1;
		uint64_t j = (limb_i % (params_ggsw->k_tilde + 1));

		// View on biGLWE(-m * sk_j * Y^i)
		GLWECiphertext glwe_normalized  = ggsw_glwe_view(res, j, i);
		GLWECiphertext input_normalized = ggsw_glwe_view(ggsw, j, i);

		glwe_normalize(module, &glwe_normalized, &input_normalized);
	}

	status = 0;

cleanup:

	return status;
}

void ggsw_add(const PvdaBackend* module, GGSWCiphertext* res, const GGSWCiphertext* ggsw_lhs,
              const GGSWCiphertext* ggsw_rhs)
{
	uint64_t nn          = res->params->params_glwe->nn;
	PolyBiv res_flattened = ggsw_as_biv(res);
	PolyBiv lhs_flattened = ggsw_as_biv(ggsw_lhs);
	PolyBiv rhs_flattened = ggsw_as_biv(ggsw_rhs);
	pvda_biv_add(module, &res_flattened, &lhs_flattened, &rhs_flattened);
}

int ggsw_mult_const(const PvdaBackend* module, GGSWCiphertext* res, const GGSWCiphertext* ggsw,
                    const BE_PolyUnivSvpPrep* u_prep)

{
	int status = -1;

	const GGSWParams* params_ggsw     = res->params;
	int64_t mat_size                  = ggsw_total_n_glwe_limbs(params_ggsw);

	// DFT-domain scratch: one entry per polynomial in the GGSW
	BE_PolyBivDFT* tmp_dft = pvda_new_biv_dft(module, mat_size);
	CHECK_ALLOC(tmp_dft, "tmp_dft's allocation failed in ggsw_mult_const");

	// Computes DFT(u * ggsw) polynomial by polynomial
	PolyBiv ggsw_flattened = ggsw_as_biv(ggsw);
	CHECK_CALL(pvda_svp_apply_dft(module, tmp_dft, mat_size, u_prep, &ggsw_flattened),
			   "svp_apply_dft failed in ggsw_mult_const");

	// Go back to Zn[X,Y]
	PolyBiv result_flattened = ggsw_as_biv(res);
	CHECK_CALL(pvda_biv_idft(module, &result_flattened, tmp_dft, mat_size),
	           "vec_znx_idft_p failed in ggsw_mult_const");

	status = 0;

cleanup:
	pvda_delete_biv_dft(module, tmp_dft);
	return status;
}

int ggsw_external_product_unprepared(const PvdaBackend* module,
                                     GLWECiphertext* res,         // result
                                     const GLWECiphertext* glwe,  // bivGLWE ciphertext
                                     const GGSWCiphertext* ggsw   // bivGGSW ciphertext
)
{
	int status = -1;

	uint64_t nn = res->params->nn;

	uint64_t nrows     = ggsw_num_rows(ggsw->params);
	uint64_t ncols_in  = glwe_params_n_limbs(ggsw->params->params_glwe);
	uint64_t ncols_out = glwe_params_n_limbs(res->params);

	BE_PolyMatVmpPrep* ggsw_pmat  = NULL;  // Prepared bivGGSW ciphertext
	BE_PolyBivDFT* result_dft = NULL;  // ExternalProduct(glwe, ggsw)
	ggsw_pmat             = pvda_new_vmp_pmat(module, nrows, ncols_in);
	result_dft            = pvda_new_biv_dft(module, ncols_out);

	CHECK_ALLOC(ggsw_pmat, "ggsw_pmat's allocation failed in ggsw_external_product_unprepared");
	CHECK_ALLOC(result_dft, "result_dft's allocation failed in ggsw_external_product_unprepared");

	PolyBiv ggsw_flattened = ggsw_as_biv(ggsw);
	CHECK_CALL(pvda_biv_to_vmp_pmat(module, ggsw_pmat, &ggsw_flattened, nrows, ncols_in),
	           "VMP matrix preparation failed in ggsw_external_product");

	PolyBiv glwe_flattened = glwe_as_biv(glwe);
	CHECK_CALL(pvda_vmp_apply_dft(module, result_dft, ncols_out, &glwe_flattened, ggsw_pmat, nrows, ncols_in),
	           "vmp_apply_dft_p failed in ggsw_external_product");

	PolyBiv result_flattened = glwe_as_biv(res);
	CHECK_CALL(pvda_biv_idft(module, &result_flattened, result_dft, ncols_out),
	           "vec_znx_idft_p failed in ggsw_external_product");

	status = 0;

cleanup:
	pvda_delete_biv_dft(module, result_dft);
	pvda_delete_vmp_pmat(module, ggsw_pmat);

	return status;
}
int ggsw_external_product_to_dft(const PvdaBackend* module, GLWECiphertextDFT* res, const GLWECiphertext* glwe,
                                 const GGSWCiphertextPrep* ggsw_prep)
{
	int status = -1;

	uint64_t nn      = res->params->nn;
	uint64_t nrows   = ggsw_num_rows(ggsw_prep->params);
	size_t ncols_in  = glwe_params_n_limbs(ggsw_prep->params->params_glwe);
	size_t ncols_out = glwe_params_n_limbs(res->params);

	PolyBiv glwe_flattened = glwe_as_biv(glwe);
	CHECK_CALL(pvda_vmp_apply_dft(module, res->vec, ncols_out, &glwe_flattened, ggsw_prep->mat, nrows, ncols_in),
	           "vmp_apply_dft_p failed in ggsw_external_product");

	status = 0;

cleanup:

	return status;
}
int ggsw_external_product(const PvdaBackend* module, GLWECiphertext* res, const GLWECiphertext* glwe,
                          const GGSWCiphertextPrep* ggsw_prep)
{
	int status = -1;

	GLWECiphertextDFT* tmp_dft = new_glwe_dft(module, res->params);
	CHECK_ALLOC(tmp_dft, "Failed allocation in ggsw external product to non-dft");

	CHECK_CALL(ggsw_external_product_to_dft(module, tmp_dft, glwe, ggsw_prep), "External product failed");
	CHECK_CALL(glwe_dft_to_coef(module, res, tmp_dft), "Failed iDFT in ggsw product");

	status = 0;
cleanup:
	delete_glwe_dft(tmp_dft);

	return status;
}

int packed_glwegadget_trace_expand_ggsw(const PvdaBackend* module, GGSWCiphertext** results, int res_size, int l_tilde,
                                        const GLWECiphertext* packed_glwegadget,
                                        const GLWEAutomorphismKeyCollection* auto_key_collection,
                                        const GGSWCiphertextPrep** sk_encryptions)
{
	assert(ggsw_params_l_tilde_a(results[0]->params) == l_tilde);
	assert(ggsw_params_l_tilde_b(results[0]->params) == l_tilde);
	int status = -1;
	GLWECiphertext** results_glwe = calloc((size_t)res_size * (size_t)l_tilde, sizeof(GLWECiphertext*));
	int64_t k_tilde               = (int64_t)results[0]->params->k_tilde;
	CHECK_ALLOC(results_glwe, "Allocation failed in GGSW trace expansion");

	/*
	 * Create dummy GLWECiphertext views for the k_tilde'th GLWE in each GGSW,
	 * that is, the ones that contain a m * 2^-jK.
	 * This way, glwe_trace_expand will fill the rows of the GGSWs that need to contain a m * 2^-jK.
	 */
	for (uint64_t prec_lvl = 1; prec_lvl <= l_tilde; ++prec_lvl)
	{
		for (uint64_t res_num = 0; res_num < res_size; ++res_num)
		{
			GLWECiphertext* tmp = malloc(sizeof(GLWECiphertext));
			CHECK_ALLOC(tmp, "Malloc failed in GGSW trace expansion");
			tmp->params                                       = results[res_num]->params->params_glwe;
			tmp->vec                                          = ggsw_glwe_view(results[res_num], k_tilde, prec_lvl).vec;
			results_glwe[(prec_lvl - 1) * res_size + res_num] = tmp;
		}
	}

	// Fills the k_tilde'th rows of GGSWs
	CHECK_CALL(glwe_trace_expand(module, results_glwe, res_size * l_tilde, packed_glwegadget, auto_key_collection),
	           "glwegadget_trace_expand failed in a GGSW trace expansion");

	// Fills the rest of rows of the GGSWs, using GGSW(-s_i) encryptions to get
	// GLWE(-s_i * m * 2^-jK) from the GLWE(m * 2^-jK) we have
	for (int res_num = 0; res_num < res_size; ++res_num)
	{
		for (uint64_t prec_lvl = 1; prec_lvl <= l_tilde; ++prec_lvl)
		{
			GLWECiphertext in = ggsw_glwe_view(results[res_num], k_tilde, prec_lvl);
			for (int i = 0; i < k_tilde; ++i)
			{
				GLWECiphertext res = ggsw_glwe_view(results[res_num], i, prec_lvl);

				// GGSW(-sk_i) HALFPROD GLWE(m * 2^-jK) = GLWE(-s_i * m * 2^-jK)
				CHECK_CALL(ggsw_external_product(module, &res, &in, sk_encryptions[i]),
				           "Relinearization external product failed in GGSW trace expansion");
				CHECK_CALL(glwe_normalize(module, &res, &res), "Normalization failed in GGSW trace expansion");
			}
		}
	}

	status = 0;
cleanup:
	if (results_glwe)
		for (uint64_t i = 0; i < res_size; ++i)
			for (uint64_t j = 0; j < l_tilde; ++j) free(results_glwe[i * l_tilde + j]);
	free(results_glwe);

	return status;
}

int packed_glwegadget_trace_expand_ggsw_prepared(const PvdaBackend* module, GGSWCiphertextPrep** results,
                                                 const GGSWParams* params_ggsw, int res_size, int l_tilde,
                                                 const GLWECiphertext* packed_glwegadget,
                                                 const GLWEAutomorphismKeyCollection* auto_key_collection,
                                                 const GGSWCiphertextPrep** sk_encryptions)
{
	int status = -1;

	GGSWCiphertext** ggsws = calloc(res_size, sizeof(GGSWCiphertextPrep*));
	CHECK_ALLOC(ggsws, "unprepared gadget allocation failed in prepared glwegadget trace expansion");
	for (int r = 0; r < res_size; ++r)
	{
		ggsws[r] = new_ggsw(params_ggsw);
		CHECK_ALLOC(ggsws[r], "GGSW allocation in trace expansion failed");
	}

	CHECK_CALL(packed_glwegadget_trace_expand_ggsw(module, ggsws, res_size, l_tilde, packed_glwegadget,
	                                               auto_key_collection, sk_encryptions),
	           "GGSW trace expansion failed");

	for (int r = 0; r < res_size; ++r)
	{
		if (!results[r])
		{
			results[r] = new_ggsw_prep(module, params_ggsw);
			CHECK_ALLOC(results[r], "GGSW prepared allocation failed in trace expansion");
		}
		CHECK_CALL(ggsw_prepare(module, results[r], ggsws[r]), "GGSW preparation in trace expansion failed");
		delete_ggsw(ggsws[r]);
		ggsws[r] = NULL;  // The cleanup block deletes the remaining ones
	}

	free(ggsws);
	return 0;
cleanup:
	if (ggsws)
	{
		for (int r = 0; r < res_size; ++r)
		{
			delete_ggsw(ggsws[r]);
		}
	}
	free(ggsws);
	return status;
}
