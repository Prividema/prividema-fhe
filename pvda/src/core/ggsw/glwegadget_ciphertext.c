#include "glwegadget_ciphertext.h"

#include <assert.h>
#include <inttypes.h>
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#include "adapter/backend_internal.h"
#include "common/error_internal.h"
#include "common/math_internal.h"
#include "ggsw_params.h"
#include "pvda/glwe/dft.h"
#include "pvda/poly/biv.h"
#include "pvda/poly/sample.h"
#include "pvda/poly/univ.h"

// =============================================
// |                                           |
// |          GLWEGadget Ciphertext            |
// |                                           |
// =============================================

GLWEGadgetCiphertext* new_glwegadget(const GLWEGadgetParams* params_glwegadget)
{
	GLWEGadgetCiphertext* glwegadget = calloc(sizeof(GLWEGadgetCiphertext), 1);
	CHECK_ALLOC(glwegadget, "alloc failed in GLWEGadget creation");

	glwegadget->params = params_glwegadget;

	glwegadget->mat = calloc(glwegadget_coef_number(params_glwegadget), sizeof(int64_t));
	CHECK_ALLOC(glwegadget->mat, "alloc failed in GLWEGadget creation");

	return glwegadget;
cleanup:
	free(glwegadget);
	return NULL;
}

void delete_glwegadget(GLWEGadgetCiphertext* glwegadget_ct)
{
	if (!glwegadget_ct) return;
	free(glwegadget_ct->mat);
	free(glwegadget_ct);
}

int glwegadget_secret_encrypt(const PvdaBackend* module, GLWEGadgetCiphertext* res, const PvdaGlweSkPrep* sk_prep,
                              const PvdaZnx* m_univ, const PvdaNoise* noise)
{
	int status = -1;

	const GLWEGadgetParams* params_glwegadget = res->params;
	const PvdaGlweParams* params_glwe         = params_glwegadget->params_glwe;

	PvdaBiv* glwe_biv_msg = pvda_biv_new(module, params_glwe->nb_limbs_mask, params_glwe->log2_base);
	CHECK_ALLOC(glwe_biv_msg, "alloc failed in GLWEGadget encryption");

	for (uint64_t i = 1; i <= params_glwegadget->l_tilde; i++)
	{
		// Computes m_univ / 2^{kappa_tilde*i}
		CHECK_CALL(pvda_znx_to_biv(module, &glwe_biv_msg->v, m_univ, params_glwegadget->kappa_tilde * i),
		           "univ_to_biv failed in compute_phase_ij");

		// View on the result position
		PvdaGlweView glwe_ct = glwegadget_glwe_view(res, i);

		//Compute: bivGLWE(&glwe_biv_msg->v) into glwe_vec (ie, add A * S)
		CHECK_CALL(pvda_glwe_encrypt(module, pvdai_backend_get_rng(module), &glwe_ct, sk_prep, &glwe_biv_msg->v, noise),
		           "GLWE encryption failed in a GLWEGadget encryption");
	}

	status = 0;

cleanup:
	pvda_biv_free(glwe_biv_msg);

	return status;
}

int glwegadget_packed_secret_encrypt(const PvdaBackend* module, const PvdaGlweView* res,
                                     const GLWEGadgetParams* params_glwegadget, const PvdaGlweSkPrep* sk_prep,
                                     const PvdaZnx* m_univ, uint64_t d, const PvdaNoise* noise)
{
	int status = -1;

	const PvdaGlweParams* params_glwe = &res->params;

	PvdaBiv* glwe_biv_msg = pvda_biv_new(module, params_glwe->nb_limbs_mask, params_glwe->log2_base);
	PvdaBiv* glwe_biv_tmp = pvda_biv_new(module, params_glwe->nb_limbs_mask, params_glwe->log2_base);
	PvdaZnx* pol_encrypt  = pvda_znx_new(params_glwe->nn);
	CHECK_ALLOC(glwe_biv_msg, "alloc failed in GLWEGadget encryption");
	CHECK_ALLOC(glwe_biv_tmp, "alloc failed in GLWEGadget encryption");
	CHECK_ALLOC(pol_encrypt, "alloc failed in GLWEGadget packed encryption");

	assert(params_glwegadget->l_tilde * d <= params_glwe->nn);

	int64_t divlog = pvdai_u64_get_log2_ceil(d * params_glwegadget->l_tilde);
	for (uint64_t i = 1; i <= params_glwegadget->l_tilde; i++)
	{
		//TODO: Can be optimised by actually only doing memset on the non-zero bytes.
		// The performance gained should be negligible and the potential for bugs is moderate.
		memset(pol_encrypt->ptr, 0, pol_encrypt->nn * sizeof(int64_t));
		memcpy(pol_encrypt->ptr + (i - 1) * d, m_univ->ptr, d * sizeof(int64_t));
		CHECK_CALL(pvda_znx_to_biv(module, &glwe_biv_tmp->v, pol_encrypt, params_glwegadget->kappa_tilde * i + divlog),
		           "univ_to_biv failed in compute_phase_ij");
		pvda_biv_add(module, &glwe_biv_msg->v, &glwe_biv_msg->v, &glwe_biv_tmp->v);
	}
	CHECK_CALL(pvda_glwe_encrypt(module, pvdai_backend_get_rng(module), res, sk_prep, &glwe_biv_msg->v, noise),
	           "GLWE encryption failed in a GLWEGadget encryption");

	status = 0;

cleanup:
	pvda_biv_free(glwe_biv_msg);
	pvda_biv_free(glwe_biv_tmp);
	pvda_znx_free(pol_encrypt);

	return status;
}

PvdaGlweView glwegadget_glwe_view(const GLWEGadgetCiphertext* glwegadget_ct, uint64_t i)
{
	const PvdaGlweParams* params_glwe = glwegadget_ct->params->params_glwe;
	uint64_t offset                   = (i - 1) * (params_glwe->nb_limbs * params_glwe->nn);
	return (PvdaGlweView){.backend = NULL, .params = *params_glwe, .ptr = glwegadget_ct->mat + offset};
}

// =============================================
// |                                           |
// |      Prepared GLWEGadget Ciphertext	   |
// |                                           |
// =============================================

GLWEGadgetCiphertextPrep* new_glwegadget_prep(const PvdaBackend* module, const GLWEGadgetParams* params_glwegadget)
{
	GLWEGadgetCiphertextPrep* glwegad_prep = calloc(1, sizeof(GLWEGadgetCiphertextPrep));
	CHECK_ALLOC(glwegad_prep, "calloc failed in GLWEGadgetPrepared creation");

	glwegad_prep->module = module;
	glwegad_prep->params = params_glwegadget;

	glwegad_prep->mat =
	    pvdai_mat_prep_new(module, params_glwegadget->l_tilde, params_glwegadget->params_glwe->nb_limbs);
	CHECK_ALLOC(glwegad_prep->mat, "prepared matrix allocation failed in new_glwegadget_prep");

	return glwegad_prep;

cleanup:
	free(glwegad_prep);
	return NULL;
}

void delete_glwegadget_prep(GLWEGadgetCiphertextPrep* glwegadget_prep_ct)
{
	if (!glwegadget_prep_ct) return;
	pvdai_mat_prep_free(glwegadget_prep_ct->module, glwegadget_prep_ct->mat);
	free(glwegadget_prep_ct);
}

int glwegadget_prepare(const PvdaBackend* module, GLWEGadgetCiphertextPrep* glwegadget_prep_ct,
                       const GLWEGadgetCiphertext* glwegadget_ct)
{
	int status = -1;

	size_t nrows = glwegadget_prep_ct->params->l_tilde;
	size_t ncols = glwegadget_prep_ct->params->params_glwe->nb_limbs;

	uint64_t nn             = glwegadget_prep_ct->params->params_glwe->nn;
	PvdaBivView gadget_flat = {.nn        = nn,
	                           .nb_limbs  = nrows * ncols,
	                           .log2_base = glwegadget_prep_ct->params->params_glwe->log2_base,
	                           .stride    = (int64_t)nn,
	                           .ptr       = glwegadget_ct->mat};
	CHECK_CALL(pvdai_mat_coef_to_prep(module, glwegadget_prep_ct->mat, &gadget_flat, nrows, ncols, NULL),
	           "VMP prepare for GLWEGadget prepare failed");

	status = 0;

cleanup:
	return status;
}
