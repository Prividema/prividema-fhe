#include "glwe_ciphertext.h"

#include <assert.h>
#include <inttypes.h>
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#include "adapter/backend_internal.h"
#include "common/error_internal.h"
#include "glwe_params.h"
#include "pvda/poly/biv.h"
#include "pvda/poly/sample.h"
#include "pvda/poly/univ.h"

// =============================================
// |                                           |
// |             GLWE Ciphertext               |
// |                                           |
// =============================================

GLWECiphertext* new_glwe(const GLWEParams* params_glwe)
{
	GLWECiphertext* glwe = malloc(sizeof(GLWECiphertext));
	CHECK_ALLOC(glwe, "glwe's malloc failed in new_glwe");

	// The GLWE does not own the GLWEParams
	glwe->params = params_glwe;

	// Initialize the vector with 0s
	glwe->vec = calloc(glwe_coef_number(params_glwe), sizeof(int64_t));
	CHECK_ALLOC(glwe->vec, "glwe->vec's calloc failed in new_glwe");

	return glwe;

cleanup:
	free(glwe);
	return NULL;
}

void delete_glwe(GLWECiphertext* glwe)
{
	if (!glwe) return;
	free(glwe->vec);
	free(glwe);
}

void glwe_copy(GLWECiphertext* dst, const GLWECiphertext* src)
{
	size_t src_size = glwe_coef_number(src->params) * sizeof(int64_t);
	size_t dst_size = glwe_coef_number(dst->params) * sizeof(int64_t);
	size_t copied   = dst_size <= src_size ? dst_size : src_size;
	// glwe_copy(x, x) is allowed: memcpy on overlapping memory is undefined, so skip it
	if (dst->vec != src->vec) memcpy(dst->vec, src->vec, copied);
	if (dst_size > copied) memset(((uint8_t*)dst->vec) + copied, 0, dst_size - copied);
}

PvdaBivView glwe_extract_poly_view(const GLWECiphertext* glwe_ct, uint64_t pos)
{
	uint64_t nn = glwe_ct->params->nn;
	uint64_t k  = glwe_ct->params->k;
	assert(pos <= k);
	uint64_t l = pos == k ? glwe_params_l_b(glwe_ct->params) : glwe_params_l_a(glwe_ct->params);
	return (PvdaBivView){.nn        = nn,
	                     .nb_limbs  = l,
	                     .log2_base = glwe_ct->params->kappa,
	                     .stride    = (int64_t)((k + 1) * nn),
	                     .ptr       = glwe_ct->vec + pos * nn};
}

PvdaBivView glwe_as_biv(const GLWECiphertext* glwe_ct)
{
	const GLWEParams* params_glwe = glwe_ct->params;
	return (PvdaBivView){.nn        = params_glwe->nn,
	                     .nb_limbs  = glwe_params_n_limbs(params_glwe),
	                     .log2_base = params_glwe->kappa,
	                     .stride    = (int64_t)params_glwe->nn,
	                     .ptr       = glwe_ct->vec};
}

int glwe_secret_encrypt_phase(const PvdaBackend* module, GLWECiphertext* glwe, const GLWESecretKeyPrepared* sk_prep,
                              const PvdaBivView* phase)
{
	int status = -1;

	const GLWEParams* params_glwe = (const GLWEParams*)glwe->params;
	// GLWE parameters
	uint64_t k     = params_glwe->k;
	uint64_t kappa = params_glwe->kappa;
	uint64_t l_a   = glwe_params_l_a(params_glwe);

	// The acc variable is used for the sum
	// As a reminder, if we denote acc_j its value at cycle j,
	// at cycle j + 1 we compute
	// acc_(j+1) = acc_j + (sk_j * limb_1(a_j) , ... , sk_j * limb_l(a_j))
	// In other words, acc is <A, SK>
	PvdaBiv* acc         = pvda_biv_new(module, glwe_params_l_a(params_glwe), params_glwe->kappa);
	PvdaBivDft* as_j_dft = pvda_biv_dft_new(module, glwe_params_l_a(params_glwe));  // DFT(sk_j) * DFT(a_j)
	PvdaBiv* as_j        = NULL;

	CHECK_ALLOC(acc, "acc's calloc failed in glwe_secret_masking");
	CHECK_ALLOC(as_j_dft, "as_j_dft's calloc failed in glwe_secret_masking");

	// Draws uniformly in Zn[X,Y] the ajs'
	// The k polynomials a_j of limb i are contiguous (k * nn coefficients), and limbs are (k + 1) * nn apart
	for (uint64_t j = 0; j < k; ++j)
	{
		PvdaBivView a_j = glwe_extract_poly_view(glwe, j);
		CHECK_CALL(pvda_biv_sample_uniform_pow2(module, pvdai_backend_get_rng(module), &a_j, kappa),
		           "A generation failed in glwe_secret_masking_dft");
	}

	// Computes Sum_j{0,k-1}[sk_j * a_j]
	if (k > 1)
	{
		as_j = pvda_biv_new(module, glwe_params_l_a(params_glwe), params_glwe->kappa);  // sk_j * a_j
		CHECK_ALLOC(as_j, "as_j's calloc failed in glwe_secret_masking");

		for (uint64_t j = 0; j < k; j++)
		{
			// The j-th component of the DFT encoding of the secret key
			PvdaZnxPrep* sk_j_univ_dft = glwe_prepared_sk_extract_poly_prep(sk_prep, j);

			// Computes DFT(sk_j) * DFT(a_j)
			PvdaBivView a_j = glwe_extract_poly_view(glwe, j);
			pvdai_biv_svp(module, as_j_dft, l_a, sk_j_univ_dft, &a_j);

			// Undo DFT to retrieve sk_j * a_j
			CHECK_CALL(pvda_biv_dft_to_coef(module, &as_j->v, as_j_dft, glwe_params_l_a(params_glwe)),
			           "vec_znx_idft_p failed in glwe_secret_encrypt_phase");

			pvda_biv_add(module, &acc->v, &acc->v, &as_j->v);
		}
	}
	else
	{
		PvdaZnxPrep* sk_j_univ_dft = glwe_prepared_sk_extract_poly_prep(sk_prep, 0);

		PvdaBivView a_0 = glwe_extract_poly_view(glwe, 0);
		pvdai_biv_svp(module, as_j_dft, l_a, sk_j_univ_dft, &a_0);

		CHECK_CALL(pvda_biv_dft_to_coef(module, &acc->v, as_j_dft, glwe_params_l_a(params_glwe)),
		           "vec_znx_idft_p failed in glwe_secret_encrypt_phase");
	}

	pvda_biv_add(module, &acc->v, &acc->v, phase);

	// The pointer to the last row of the ciphertext vector (B)
	PvdaBivView b = glwe_extract_poly_view(glwe, k);

	// Normalize acc (B) and put it in the result variable
	CHECK_CALL(pvda_biv_normalize(module, &b, &acc->v),
	           "vec_znx_normalize_base2k_p failed in glwe_secret_encrypt_phase");

	status = 0;

cleanup:
	pvda_biv_free(as_j);
	pvda_biv_dft_free(module, as_j_dft);
	pvda_biv_free(acc);

	return status;
}

int glwe_secret_encrypt_rnx(const PvdaBackend* module, GLWECiphertext* res, const GLWESecretKeyPrepared* sk_prep,
                            const PvdaRnx* m_univ_rnx)
{
	int status         = -1;
	PvdaBiv* biv_phase = pvda_biv_new(module, glwe_params_l_a(res->params), res->params->kappa);
	PvdaBiv* biv_noise = pvda_biv_new(module, glwe_params_l_a(res->params), res->params->kappa);
	CHECK_ALLOC(biv_phase, "Bivariate phase allocation failed in GLWE encryption");
	CHECK_ALLOC(biv_noise, "Bivariate noise allocation failed in GLWE encryption");

	CHECK_CALL(pvda_rnx_to_biv(module, &biv_phase->v, m_univ_rnx, 0),
	           "failed univ to biv conversion in glwe encryption");
	CHECK_CALL(pvda_glwe_sample_noise(module, res->params, &biv_noise->v), "Noise sampling failed in GLWE encryption");
	CHECK_CALL(pvda_biv_add(module, &biv_phase->v, &biv_phase->v, &biv_noise->v),
	           "Noise addition failed in GLWE encryption");

	CHECK_CALL(glwe_secret_encrypt_phase(module, res, sk_prep, &biv_phase->v), "masking failed in glwe encryption");

	status = 0;
cleanup:
	pvda_biv_free(biv_phase);
	pvda_biv_free(biv_noise);
	return status;
}

int glwe_secret_encrypt_tnx(const PvdaBackend* module, GLWECiphertext* res, const GLWESecretKeyPrepared* sk_prep,
                            const PvdaTnx* m_univ_tnx)
{
	int status = -1;

	PvdaBiv* biv_phase = pvda_biv_new(module, glwe_params_l_a(res->params), res->params->kappa);
	PvdaBiv* biv_noise = pvda_biv_new(module, glwe_params_l_a(res->params), res->params->kappa);
	CHECK_ALLOC(biv_phase, "Bivariate phase allocation failed in GLWE encryption");
	CHECK_ALLOC(biv_noise, "Bivariate noise allocation failed in GLWE encryption");

	CHECK_CALL(pvda_tnx_to_biv(module, &biv_phase->v, m_univ_tnx, 0),
	           "failed univ to biv conversion in glwe encryption");
	CHECK_CALL(pvda_glwe_sample_noise(module, res->params, &biv_noise->v), "Noise sampling failed in GLWE encryption");
	CHECK_CALL(pvda_biv_add(module, &biv_phase->v, &biv_phase->v, &biv_noise->v),
	           "Noise addition failed in GLWE encryption");
	CHECK_CALL(glwe_secret_encrypt_phase(module, res, sk_prep, &biv_phase->v), "masking failed in glwe encryption");

	status = 0;
cleanup:
	pvda_biv_free(biv_phase);
	pvda_biv_free(biv_noise);
	return status;
}

int glwe_secret_decrypt(const PvdaBackend* module, PvdaBivView* res, const GLWESecretKeyPrepared* sk_prep,
                        const GLWECiphertext* glwe)
{
	const GLWEParams* params_glwe = glwe->params;

	int status = -1;

	// GLWE parameters
	uint64_t k   = params_glwe->k;
	uint64_t l_a = glwe_params_l_a(params_glwe);

	// Variables
	PvdaBiv* acc = pvda_biv_new(module, glwe_params_l_a(params_glwe), params_glwe->kappa);  // -Sum_j{0,k-1}[sk_j * a_j]
	PvdaBivDft* as_j_dft = pvda_biv_dft_new(module, glwe_params_l_a(params_glwe));          // DFT(sk_j * a_j)
	PvdaBiv* as_j        = pvda_biv_new(module, glwe_params_l_a(params_glwe), params_glwe->kappa);  // sk_j * a_j

	CHECK_ALLOC(acc, "acc's calloc failed in glwe_secret_demasking_ggsw_lib");
	CHECK_ALLOC(as_j_dft, "as_j_dft's calloc failed in glwe_secret_demasking_ggsw_lib");
	CHECK_ALLOC(as_j, "as_j's calloc failed in glwe_secret_demasking_ggsw_lib");

	// Computes acc = -Sum_j{0,k-1}[sk_j * a_j]
	for (uint64_t j = 0; j < k; j++)
	{
		// The j-th component of the secret key in DFT form and the bivGLWE/GLW ciphertext respectively
		PvdaZnxPrep* sk_j_univ_dft = glwe_prepared_sk_extract_poly_prep(sk_prep, j);
		//const PvdaZnx* a_j        = glwe_extract_start_poly(glwe, j);

		PvdaBivView a_j = glwe_extract_poly_view(glwe, j);
		pvdai_biv_svp(module, as_j_dft, l_a, sk_j_univ_dft, &a_j);

		// Computes sk_j * a_j by inverting the DFT
		CHECK_CALL(pvda_biv_dft_to_coef(module, &as_j->v, as_j_dft, glwe_params_l_a(params_glwe)),
		           "vec_znx_idft_p failed in glwe_secret_demasking_ggsw_lib");

		// And subs it to acc
		pvda_biv_sub(module, &acc->v, &acc->v, &as_j->v);
	}

	// Computes acc = b - Sum_j{0,k-1}[sk_j * a_j]
	PvdaBivView b = glwe_extract_poly_view(glwe, k);

	// acc += b <=> acc = b - sum(sk_j*a_j)
	pvda_biv_add(module, &acc->v, &acc->v, &b);
	//normalize acc into result
	CHECK_CALL(pvda_biv_normalize(module, res, &acc->v),
	           "vec_znx_normalize_base2k_p failed in glwe_secret_demasking_ggsw_lib");

	status = 0;

cleanup:
	pvda_biv_free(as_j);
	pvda_biv_dft_free(module, as_j_dft);
	pvda_biv_free(acc);

	return status;
}

// =============================================
// |                                           |
// |           GLWE Ciphertext DFT             |
// |                                           |
// =============================================

GLWECiphertextDFT* new_glwe_dft(const PvdaBackend* module, const GLWEParams* params_glwe)
{
	GLWECiphertextDFT* glwe_dft = malloc(sizeof(GLWECiphertextDFT));
	CHECK_ALLOC(glwe_dft, "glwe_dft's malloc failed in new_glwe_dft.");

	// The GLWE does not own the GLWEParams
	glwe_dft->module = module;
	glwe_dft->params = params_glwe;

	// Backend-allocated DFT vector, one entry per limb, initialized to 0 by the backend
	glwe_dft->vec = pvdai_biv_dft_new(module, glwe_params_n_limbs(params_glwe));
	CHECK_ALLOC(glwe_dft->vec, "glwe_dft's calloc failed in new_glwe_dft.");

	return glwe_dft;

cleanup:
	free(glwe_dft);
	return NULL;
}

void delete_glwe_dft(GLWECiphertextDFT* glwe)
{
	if (!glwe) return;
	pvdai_biv_dft_free(glwe->module, glwe->vec);
	free(glwe);
}

// =============================================
// |                                           |
// |        GLWE Ciphertext Transforms         |
// |                                           |
// =============================================

int glwe_coef_to_dft(const PvdaBackend* module, GLWECiphertextDFT* res_dft, const GLWECiphertext* glwe_ct)
{
	PvdaBivView glwe_flattened = glwe_as_biv(glwe_ct);
	int status = pvdai_biv_coef_to_dft(module, res_dft->vec, &glwe_flattened, glwe_params_n_limbs(glwe_ct->params));
	if (status < 0) pvdai_log_print(PVDA_LOG_ERROR, "DFT on GLWE failed");
	return status;
}

int glwe_dft_to_coef(const PvdaBackend* module, GLWECiphertext* res_ct, const GLWECiphertextDFT* glwe_dft)
{
	PvdaBivView glwe_flattened = glwe_as_biv(res_ct);
	int status =
	    pvdai_biv_dft_to_coef(module, &glwe_flattened, glwe_dft->vec, glwe_params_n_limbs(glwe_dft->params), NULL);
	if (status < 0) pvdai_log_print(PVDA_LOG_ERROR, "iDFT on GLWE failed");
	return status;
}

// =============================================
// |                                           |
// |        	  Debug Functions              |
// |                                           |
// =============================================

int glwe_print_coefs(const PvdaBackend* module, const GLWECiphertext* glwe, const GLWESecretKeyPrepared* sk_prep, int n,
                     int shft)
{
	int status = -1;

	PvdaBiv* result_biv = pvda_biv_new(module, glwe_params_l_a(glwe->params), glwe->params->kappa);
	PvdaTnx* result_tnx = pvda_tnx_new(glwe->params->nn);
	CHECK_ALLOC(result_biv, "Allocation failed in glwe_print_coefs");
	CHECK_ALLOC(result_tnx, "Allocation failed in glwe_print_coefs");
	//glwe_normalize(module, glwe, glwe);
	CHECK_CALL(glwe_secret_decrypt(module, &result_biv->v, sk_prep, glwe),
	           "GLWE decryption in glwe_print_coefs function failed");
	CHECK_CALL(pvda_biv_to_tnx(module, result_tnx, &result_biv->v, 0),
	           "Bivariate to TnX conversion failed in glwe_print_coefs function");

	for (int i = 0; i < n; ++i)
	{
		if (shft)
		{
			uint64_t rval = ((uint64_t)result_tnx->ptr[i] + (1ull << (shft - 1))) >> shft;
			printf("%" PRIx64 " (%" PRIu64 ")  ", result_tnx->ptr[i], rval);
		}
		else
			printf("%" PRIx64 " (%" PRId64 ") ", result_tnx->ptr[i], (int64_t)result_tnx->ptr[i]);
	}
	status = 0;

cleanup:
	pvda_biv_free(result_biv);
	pvda_tnx_free(result_tnx);
	return status;
}