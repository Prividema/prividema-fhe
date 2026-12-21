#include "glwe_arithmetic.h"

#include <string.h>

#include "adapter/backend_internal.h"
#include "common/error_internal.h"
#include "glwe_ciphertext.h"
#include "glwe_key.h"
#include "glwe_params.h"
#include "pvda/poly/biv.h"
#include "pvda/poly/sample.h"
#include "pvda/poly/univ.h"

int glwe_normalize(const PvdaBackend* module, GLWECiphertext* res, const GLWECiphertext* glwe)
{
	int status = -1;

	// bivGLWE parameters
	uint64_t k = res->params->k;

	for (uint64_t j = 0; j <= k; j++)
	{
		PvdaBivView aj_biv  = glwe_extract_poly_view(glwe, j);
		PvdaBivView res_biv = glwe_extract_poly_view(res, j);
		CHECK_CALL(pvda_biv_normalize(module, &res_biv, &aj_biv),
		           "vec_znx_normalize_base2k_p failed in glwe_normalize");
	}
	status = 0;

cleanup:

	return status;
}

int glwe_add(const PvdaBackend* module, GLWECiphertext* res, const GLWECiphertext* glwe_lhs,
             const GLWECiphertext* glwe_rhs)
{
	PvdaBivView lhs_flattened = glwe_as_biv(glwe_lhs);
	PvdaBivView rhs_flattened = glwe_as_biv(glwe_rhs);
	PvdaBivView res_flattened = glwe_as_biv(res);
	return pvdai_biv_add(module, &res_flattened, &lhs_flattened, &rhs_flattened);
}

int glwe_sub(const PvdaBackend* module, GLWECiphertext* res, const GLWECiphertext* glwe_lhs,
             const GLWECiphertext* glwe_rhs)
{
	PvdaBivView lhs_flattened = glwe_as_biv(glwe_lhs);
	PvdaBivView rhs_flattened = glwe_as_biv(glwe_rhs);
	PvdaBivView res_flattened = glwe_as_biv(res);
	return pvdai_biv_sub(module, &res_flattened, &lhs_flattened, &rhs_flattened);
}

int glwe_negate(const PvdaBackend* module, GLWECiphertext* res, const GLWECiphertext* glwe)
{
	PvdaBivView glwe_flattened = glwe_as_biv(glwe);
	PvdaBivView res_flattened  = glwe_as_biv(res);
	return pvdai_biv_neg(module, &res_flattened, &glwe_flattened);
}

int glwe_mult_const(const PvdaBackend* module, GLWECiphertext* res, const PvdaZnxPrep* u_dft,
                    const GLWECiphertext* glwe)
{
	int status = -1;

	GLWECiphertextDFT* u_glwe_dft = new_glwe_dft(module, glwe->params);

	CHECK_ALLOC(u_glwe_dft, "u_glwe_dft's malloc failed in glwe_mult_const.");

	// Computes DFT(u * glwe)
	PvdaBivView glwe_flattened = glwe_as_biv(glwe);
	pvdai_biv_svp(module, u_glwe_dft->vec, glwe_params_n_limbs(res->params), u_dft, &glwe_flattened);

	// Computes it out of the DFT domain
	status = glwe_dft_to_coef(module, res, u_glwe_dft);

cleanup:
	delete_glwe_dft(u_glwe_dft);
	return status;
}

int glwe_dft_add(const PvdaBackend* module, GLWECiphertextDFT* res_dft, const GLWECiphertextDFT* glwe_lhs_dft,
                 const GLWECiphertextDFT* glwe_rhs_dft)
{
	// Computes result = lhs + rhs in the DFT domain, one polynomial per limb
	return pvdai_biv_dft_add(module, res_dft->vec, glwe_params_n_limbs(res_dft->params), glwe_lhs_dft->vec,
	                         glwe_params_n_limbs(glwe_lhs_dft->params), glwe_rhs_dft->vec,
	                         glwe_params_n_limbs(glwe_rhs_dft->params));
}

int glwe_dft_mult_const(const PvdaBackend* module, GLWECiphertextDFT* res_dft, const PvdaZnxPrep* u_dft,
                        const GLWECiphertextDFT* glwe_dft)
{
	// Computes DFT(u * glwe)
	return pvdai_biv_dft_svp(module, res_dft->vec, glwe_params_n_limbs(res_dft->params), u_dft, glwe_dft->vec,
	                         glwe_params_n_limbs(glwe_dft->params));
}
