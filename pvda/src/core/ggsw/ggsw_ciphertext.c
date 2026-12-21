#include "ggsw_ciphertext.h"

#include <assert.h>
#include <stdint.h>
#include <stdlib.h>

#include "adapter/backend_internal.h"
#include "common/error_internal.h"
#include "ggsw_params.h"
#include "pvda/glwe/dft.h"
#include "pvda/glwe/params.h"
#include "pvda/poly/biv.h"
#include "pvda/poly/sample.h"
#include "pvda/poly/univ.h"

// bivGGSW Part (begin)

GGSWCiphertext* new_ggsw(const GGSWParams* params_ggsw)
{
	// The bivGGSW does not own the GGSWParams
	GGSWCiphertext* ggsw = malloc(sizeof(GGSWCiphertext));
	CHECK_ALLOC(ggsw, "malloc in new_ggsw");

	ggsw->params = params_ggsw;

	// Initialize the bivGGSW ciphertext with 0s
	ggsw->mat = calloc(ggsw_coef_number(params_ggsw), sizeof(int64_t));
	CHECK_ALLOC(ggsw->mat, "calloc in new_ggsw");

	return ggsw;
cleanup:

	free(ggsw);
	return NULL;
}

void delete_ggsw(GGSWCiphertext* ggsw)
{
	if (!ggsw) return;
	free(ggsw->mat);
	free(ggsw);
}

PvdaGlweView ggsw_glwe_view(const GGSWCiphertext* ggsw_ct, int64_t sk_idx, int64_t prec_lvl)
{
	assert(prec_lvl >= 1);

	// bivGLWE parameters
	const PvdaGlweParams* params_glwe = ggsw_ct->params->params_glwe;

	// bivGGSW parameters
	uint64_t k_tilde = ggsw_ct->params->k_tilde;

	uint64_t offset = ((prec_lvl - 1) * (k_tilde + 1) + sk_idx) * (params_glwe->nb_limbs * params_glwe->nn);
	return (PvdaGlweView){.backend = NULL, .params = *params_glwe, .ptr = ggsw_ct->mat + offset};
}

PvdaBivView ggsw_as_biv(const GGSWCiphertext* ggsw_ct)
{
	const GGSWParams* params_ggsw     = ggsw_ct->params;
	const PvdaGlweParams* glwe_params = params_ggsw->params_glwe;
	return (PvdaBivView){.nn        = glwe_params->nn,
	                     .nb_limbs  = ggsw_total_n_glwe_limbs(params_ggsw),
	                     .log2_base = glwe_params->log2_base,
	                     .stride    = (int64_t)glwe_params->nn,
	                     .ptr       = ggsw_ct->mat};
}

int ggsw_secret_encrypt(const PvdaBackend* module, GGSWCiphertext* res, const PvdaGlweSkPrep* sk_prep,
                        const PvdaZnx* m_univ, const PvdaNoise* noise)
{
	int status = -1;

	const GGSWParams* params_ggsw     = res->params;
	const PvdaGlweParams* params_glwe = params_ggsw->params_glwe;
	if (params_ggsw->k_tilde > params_ggsw->params_glwe->k)
		return pvdai_log_print_error(PVDA_STATUS_INVALID_ARGUMENT,
		                             "k_tilde should not be greater than k in ggsw_secret_encrypt");

	// bivGLWE parameters
	uint64_t nn      = params_glwe->nn;
	uint64_t k_tilde = params_ggsw->k_tilde;

	// Variables
	PvdaZnxDft* m_univ_dft     = pvda_znx_dft_new(module);       // DFT(msg)
	PvdaZnxDft* m_skj_univ_dft = pvda_znx_dft_new(module);       // DFT(msg * sk_j)
	PvdaZnx* m_skj_univ        = pvda_znx_new(params_glwe->nn);  // -msg * sk_j
	// Temp space for -m * sk * 2^{-kappa_tilde}
	PvdaBiv* glwe_biv_msg = pvda_biv_new(module, params_glwe->nb_limbs_mask, params_glwe->log2_base);

	CHECK_ALLOC(m_univ_dft, "malloc failed in ggsw_secret_encrypt");
	CHECK_ALLOC(m_skj_univ_dft, "malloc failed in ggsw_secret_encrypt");
	CHECK_ALLOC(m_skj_univ, "malloc failed in ggsw_secret_encrypt");
	CHECK_ALLOC(glwe_biv_msg, "malloc failed in ggsw_secret_encrypt");

	// Computes DFT(msg)
	pvda_znx_coef_to_dft(module, m_univ_dft, m_univ);

	for (uint64_t ij = 0; ij < ggsw_num_rows(params_ggsw); ++ij)
	{
		uint64_t j = (ij % (k_tilde + 1));
		uint64_t i = ij / (k_tilde + 1) + 1;
		{
			// For j < k_tilde, m_skj_univ is -m * skj
			// For j = k_tilde we skip this and we get it from m_univ directly
			if (j < k_tilde)
			{
				// Computes DFT(msg * sk_j)
				CHECK_CALL(pvdai_biv_dft_svp(module, pvdai_znx_dft_view(module, m_skj_univ_dft), 1,
				                             pvda_glwe_sk_prep_get_poly(sk_prep, j),
				                             pvdai_znx_dft_view_const(module, m_univ_dft), 1),
				           "svp_apply_dft_to_dft failed in ggsw_secret_encrypt");

				// Invert the DFT to get -msg * sk_j
				CHECK_CALL(pvda_znx_dft_to_coef(module, m_skj_univ, m_skj_univ_dft),
				           "vec_znx_idft_p failed in compute_phase_ij");

				// Negate in coefficient space to get -msg * sk_j
				for (uint64_t p = 0; p < nn; ++p) m_skj_univ->ptr[p] = -m_skj_univ->ptr[p];
			}

			CHECK_CALL(pvda_znx_to_biv(module, &glwe_biv_msg->v, (j == k_tilde) ? m_univ : m_skj_univ,
			                           params_ggsw->kappa_tilde * i),
			           "univ_to_biv failed in compute_phase_ij");
		}
		// View on the result positiopn
		PvdaGlweView glwe_ct = ggsw_glwe_view(res, j, i);

		//Compute: bivGLWE(&glwe_biv_msg->v) into glwe_vec
		CHECK_CALL(pvda_glwe_encrypt(module, pvdai_backend_get_rng(module), &glwe_ct, sk_prep, &glwe_biv_msg->v, noise),
		           "GLWE encryption failed in ggsw_secret_encrypt");
	}

	status = 0;

cleanup:
	pvda_biv_free(glwe_biv_msg);
	pvda_znx_dft_free(module, m_skj_univ_dft);
	pvda_znx_free(m_skj_univ);
	pvda_znx_dft_free(module, m_univ_dft);

	return status;
}
// bivGGSW DFT PART (begin)

GGSWCiphertextPrep* new_ggsw_prep(const PvdaBackend* module, const GGSWParams* params_ggsw)
{
	GGSWCiphertextPrep* ggsw_prep = calloc(1, sizeof(GGSWCiphertextPrep));
	CHECK_ALLOC(ggsw_prep, "calloc failed in new_ggsw_prep");

	ggsw_prep->module = module;
	ggsw_prep->params = params_ggsw;

	// Same dimensions as the ones used by ggsw_prepare
	ggsw_prep->mat = pvdai_mat_prep_new(module, ggsw_num_rows(params_ggsw), params_ggsw->params_glwe->nb_limbs);
	CHECK_ALLOC(ggsw_prep->mat, "prepared matrix allocation failed in new_ggsw_prep");

	return ggsw_prep;
cleanup:
	free(ggsw_prep);
	return NULL;
}

void delete_ggsw_prep(GGSWCiphertextPrep* ggsw_prep)
{
	if (!ggsw_prep) return;
	pvdai_mat_prep_free(ggsw_prep->module, ggsw_prep->mat);
	free(ggsw_prep);
}

int ggsw_prepare(const PvdaBackend* module, GGSWCiphertextPrep* ggsw_prep, const GGSWCiphertext* ggsw_ct)
{
	int status = -1;

	size_t nrows = ggsw_prep->params->ciphertext_nb_limbs_tilde;
	size_t ncols = ggsw_prep->params->params_glwe->nb_limbs;

	PvdaBivView ggsw_flattened = ggsw_as_biv(ggsw_ct);
	CHECK_CALL(pvdai_mat_coef_to_prep(module, ggsw_prep->mat, &ggsw_flattened, nrows, ncols, NULL),
	           "ggsw_prepare(): VMP prepare failed");

	status = 0;
cleanup:
	return status;
}
