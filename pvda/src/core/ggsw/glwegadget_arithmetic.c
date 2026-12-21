#include "glwegadget_arithmetic.h"

#include <assert.h>
#include <stdint.h>
#include <stdlib.h>
#include <string.h>

#include "backend.h"
#include "backend_arithmetic.h"
#include "bivariate_polynomial.h"
#include "ggsw_params.h"
#include "glwe_arithmetic.h"
#include "glwe_ciphertext.h"
#include "glwe_key.h"
#include "glwe_params.h"
#include "glwegadget_ciphertext.h"
#include "glwegadget_key.h"
#include "univariate_polynomial.h"
#include "utils.h"

int glwegadget_half_prod(const PvdaBackend* module, GLWECiphertext* res,
                         const GLWEGadgetCiphertextPrep* glwegadget_prep_ct, const PolyBiv* a)
{
	int status = -1;

	size_t nrows     = glwegadget_prep_ct->params->l_tilde;
	uint64_t nn      = glwegadget_prep_ct->params->params_glwe->nn;
	size_t ncols_in  = glwe_params_n_limbs(glwegadget_prep_ct->params->params_glwe);
	size_t ncols_out = glwe_params_n_limbs(res->params);

	GLWECiphertextDFT* glwe_dft = new_glwe_dft(module, res->params);
	CHECK_ALLOC(glwe_dft, "Allocation failed in half-product");

	CHECK_CALL(pvda_vmp_apply_dft(module, glwe_dft->vec, ncols_out, a, glwegadget_prep_ct->mat, nrows, ncols_in),
	           "vmp apply failed in half product");

	CHECK_CALL(glwe_dft_to_coef(module, res, glwe_dft),
	           "conversion from GLWE DFT to coefs failed in GLWEGadget half product");
	status = 0;
cleanup:
	delete_glwe_dft(glwe_dft);

	return status;
}

int glwegadget_half_prod_dft_to_dft(const PvdaBackend* module, GLWECiphertextDFT* res_dft,
                                    const GLWEGadgetCiphertextPrep* glwegadget_prep_ct, const BE_PolyBivDFT* a_dft)
{
	int status = -1;

	size_t nrows     = glwegadget_prep_ct->params->l_tilde;
	size_t ncols_in  = glwe_params_n_limbs(glwegadget_prep_ct->params->params_glwe);
	size_t ncols_out = glwe_params_n_limbs(res_dft->params);

	CHECK_CALL(pvda_vmp_apply_dft_to_dft(module, res_dft->vec, ncols_out, a_dft, nrows, glwegadget_prep_ct->mat, nrows,
	                                     ncols_in),
	           "vmp apply failed in half product");

	status = 0;
cleanup:
	return status;
}

int glwegadget_half_prod_prepared_to_dft(const PvdaBackend* module, GLWECiphertextDFT* res_dft,
                                         const GLWEGadgetCiphertextPrep* glwegadget_prep_ct,
                                         const BE_PolyBivVmpPrep* a_prep)
{
	int status = -1;

	size_t nrows     = glwegadget_prep_ct->params->l_tilde;
	size_t ncols_in  = glwe_params_n_limbs(glwegadget_prep_ct->params->params_glwe);
	size_t ncols_out = glwe_params_n_limbs(res_dft->params);

	CHECK_CALL(pvda_vmp_apply_prepared_to_dft(module, res_dft->vec, ncols_out, a_prep, nrows, glwegadget_prep_ct->mat,
	                                          nrows, ncols_in),
	           "vmp apply failed in half product");

	status = 0;
cleanup:
	return status;
}

int glwe_ksk_generate(const PvdaBackend* module, GLWEKSK* glwe_ksk, const GLWESecretKeyPrepared* new_key,
                      const GLWESecretKeyPrepared* old_key)
{
	int status = -1;

	uint64_t k  = new_key->k;
	uint64_t nn = new_key->nn;

	GLWEGadgetCiphertext* glwegad_tmp = new_glwegadget(glwe_ksk->params);

	CHECK_ALLOC(glwegad_tmp, "GLWEGadget allocation failed in KSK preparation");

	for (int i = 0; i < k; ++i)
	{
		GLWEGadgetCiphertextPrep* gadget_ciph = glwe_ksk->enc_s[i];

		//GLWEGadget(sigma_p(sk_i))
		CHECK_CALL(
		    glwegadget_secret_encrypt(module, glwegad_tmp, new_key, glwe_sk_prepared_extract_poly_coefs(old_key, i)),
		    "GLWEGadget encryption failed in KSK preparation");
		CHECK_CALL(glwegadget_prepare(module, gadget_ciph, glwegad_tmp),
		           "GLWEGadget preparation failed in KSK preparation");
	}

	status = 0;
cleanup:
	delete_glwegadget(glwegad_tmp);
	return status;
}

int glwe_automorphism_key_generate(const PvdaBackend* module, GLWEAutomorphismKey* automorphism_key,
                                   const GLWESecretKeyPrepared* sk_prep, int automorphism_p)
{
	int status = -1;

	// Every pointer released at cleanup is set before the first jump to it
	GLWEGadgetCiphertext* glwegad_tmp = NULL;
	PolyUnivZnx* auto_sk_tmp          = NULL;

	if (!(automorphism_p & 1))
	{  //If automorphism_p is even
		RAISE_ERROR("Cannot prepare automorphism key for even p, operation is not well-defined");
	}

	uint64_t k  = sk_prep->k;
	uint64_t nn = sk_prep->nn;

	glwegad_tmp = new_glwegadget(automorphism_key->glwe_ksk->params);
	auto_sk_tmp = new_univ_znx(automorphism_key->glwe_ksk->params->params_glwe);

	CHECK_ALLOC(glwegad_tmp, "GLWEGadget allocation failed in automorphism key computation");
	CHECK_ALLOC(auto_sk_tmp, "Allocation failed in automorphism key computation");

	automorphism_key->automorphism_p = automorphism_p;

	for (int i = 0; i < k; ++i)
	{
		GLWEGadgetCiphertextPrep* gadget_ciph = automorphism_key->glwe_ksk->enc_s[i];

		//sigma_p (sk_i)
		pvda_univ_znx_automorphism(module, automorphism_p, auto_sk_tmp, glwe_sk_prepared_extract_poly_coefs(sk_prep, i));

		for (uint64_t j = 0; j < nn; ++j)
		{
			auto_sk_tmp[j] = -auto_sk_tmp[j];
		}

		//GLWEGadget(sigma_p(sk_i))
		CHECK_CALL(glwegadget_secret_encrypt(module, glwegad_tmp, sk_prep, auto_sk_tmp),
		           "GLWEGadget encryption failed in automorphism key computation");
		CHECK_CALL(glwegadget_prepare(module, gadget_ciph, glwegad_tmp),
		           "GLWEGadget preparation failed in automorphism key computation");
	}

	status = 0;
cleanup:
	delete_glwegadget(glwegad_tmp);
	delete_univ_znx(auto_sk_tmp);
	return status;
}

int glwegadget_automorphism(const PvdaBackend* module, GLWECiphertext* res, const GLWEAutomorphismKey* automorphism_key,
                            const GLWECiphertext* glwe)
{
	int status = -1;

	uint64_t nn            = res->params->nn;
	uint64_t k             = res->params->k;
	size_t nrows           = automorphism_key->glwe_ksk->params->l_tilde;
	uint64_t l_b_result    = glwe_params_l_b(res->params);
	int64_t automorphism_p = automorphism_key->automorphism_p;

	// This is the maximum internal precision of the result.
	// It is the maximum of the input b precision and the number of columns (GLWEGadget l_tilde precision) in the
	// key-switching key
	uint64_t biv_l = l_b_result > nrows ? l_b_result : nrows;
	if (k == 1)
	{
		PolyBiv* auto_tmp = new_biv_custom_params(res->params->nn, biv_l);
		CHECK_ALLOC(auto_tmp, "Allocation failed in automorphism");

		// auto_tmp = auto_p(a)
		PolyBiv a = glwe_extract_poly_view(glwe, 0);
		biv_automorphism(module, automorphism_p, auto_tmp, &a);

		// result = halfProd(C_auto(-s), auto(a)) = -halfProd(C_auto(s), a)
		CHECK_CALL(glwegadget_half_prod(module, res, automorphism_key->glwe_ksk->enc_s[0], auto_tmp),
		           "half product in automorphism failed");

		// auto_tmp = auto_p(b)
		PolyBiv b = glwe_extract_poly_view(glwe, k);
		biv_automorphism(module, automorphism_p, auto_tmp, &b);

		// result += auto_tmp ==> result = -halfProd(c_auto(s), auto(a)) + (0, auto(b))
		PolyBiv result_b = glwe_extract_poly_view(res, k);
		biv_add(module, &result_b, &result_b, auto_tmp);

		status = 0;
	cleanup:
		delete_biv(auto_tmp);
	}
	else
	{
		PolyBiv* auto_tmp        = new_biv_custom_params(res->params->nn, biv_l);
		GLWECiphertext* glwe_tmp = new_glwe(res->params);

		CHECK_ALLOC_LABEL(auto_tmp, "Allocation failed in automorphism", cleanup2);
		CHECK_ALLOC_LABEL(glwe_tmp, "GLWE allocation failed in automorphism", cleanup2);

		// auto_tmp = auto_p(a_0)
		PolyBiv a_0 = glwe_extract_poly_view(glwe, 0);
		biv_automorphism(module, automorphism_p, auto_tmp, &a_0);

		// result = halfProd(C_auto(-s_0), auto(a_0))
		CHECK_CALL_LABEL(glwegadget_half_prod(module, res, automorphism_key->glwe_ksk->enc_s[0], auto_tmp),
		                 "half product in automorphism failed", cleanup2);

		for (int i = 1; i < k; ++i)
		{
			// auto_tmp = auto_p(a_i)
			PolyBiv a_i = glwe_extract_poly_view(glwe, i);
			biv_automorphism(module, automorphism_p, auto_tmp, &a_i);

			// result = halfProd(C_auto(-s_i), auto(a_i)) = -halfProd(C_auto(s_i), a_i)
			CHECK_CALL_LABEL(glwegadget_half_prod(module, glwe_tmp, automorphism_key->glwe_ksk->enc_s[i], auto_tmp),
			                 "half product in automorphism failed", cleanup2);

			glwe_add(module, res, res, glwe_tmp);
		}

		// auto_tmp = auto_p(b)
		PolyBiv b = glwe_extract_poly_view(glwe, k);
		biv_automorphism(module, automorphism_p, auto_tmp, &b);

		// result += auto_tmp ==> result = -sum_i(halfProd(c_auto(s), auto(a_i))) + (0, auto(b))
		PolyBiv result_b = glwe_extract_poly_view(res, k);
		biv_add(module, &result_b, &result_b, auto_tmp);
		status = 0;
	cleanup2:
		delete_biv(auto_tmp);
		delete_glwe(glwe_tmp);
	}

	return status;
}

int glwe_to_glwe_keyswitch(const PvdaBackend* module, GLWECiphertext* res, const GLWEKSK* glwe_ksk,
                           const GLWECiphertext* glwe_ct)
{
	int status = -1;

	uint64_t k = res->params->k;

	if (k == 1)
	{
		PolyBiv a = glwe_extract_poly_view(glwe_ct, 0);
		//result = GLWE_k(k_new) \hp a
		//result = C_k(k_new) \hp a
		CHECK_CALL(glwegadget_half_prod(module, res, glwe_ksk->enc_s[0], &a), "half product in automorphism failed");

		// result = - (C_k(k_new) \hp a)
		glwe_negate(module, res, res);

		PolyBiv b        = glwe_extract_poly_view(glwe_ct, k);
		PolyBiv result_b = glwe_extract_poly_view(res, k);
		//result = (0, b) - result = (0, b) - (C_k(k_new) \hp a)
		biv_add(module, &result_b, &result_b, &b);

		status = 0;
	cleanup:;
	}
	else
	{
		GLWECiphertext* glwe_tmp = new_glwe(res->params);

		CHECK_ALLOC_LABEL(glwe_tmp, "GLWE allocation failed in automorphism", cleanup2);

		PolyBiv a_0 = glwe_extract_poly_view(glwe_ct, 0);

		//result = GLWE_k(k_new[0]) \hp a_0
		//result = C_k(k_new[0]) \hp a_0
		CHECK_CALL_LABEL(glwegadget_half_prod(module, res, glwe_ksk->enc_s[0], &a_0),
		                 "half product in automorphism failed", cleanup2);

		for (int i = 1; i < k; ++i)
		{
			PolyBiv a_i = glwe_extract_poly_view(glwe_ct, i);

			//result += C_k(k_new[i]) \hp a_i
			//result = sum_{j=0}^{j=i} (C_k(k_new[j]) \hp a_j) (LOOP INVARIANT)
			CHECK_CALL_LABEL(glwegadget_half_prod(module, glwe_tmp, glwe_ksk->enc_s[i], &a_i),
			                 "half product in automorphism failed", cleanup2);

			glwe_add(module, res, res, glwe_tmp);
		}

		//result = -sum_{j=0}^{j=k-1} (C_k(k_new[j]) \hp a_j)
		glwe_negate(module, res, res);

		PolyBiv b        = glwe_extract_poly_view(glwe_ct, k);
		PolyBiv result_b = glwe_extract_poly_view(res, k);
		biv_add(module, &result_b, &result_b, &b);
		status = 0;
	cleanup2:
		delete_glwe(glwe_tmp);
	}

	return status;
}

int glwe_trace_expand(const PvdaBackend* module, GLWECiphertext** results, int res_size, const GLWECiphertext* glwe_ct,
                      const GLWEAutomorphismKeyCollection* auto_key_collection)
{
	int status = -1;

	uint64_t nn = glwe_ct->params->nn;

	glwe_copy(results[0], glwe_ct);

	// m = 2^ceil(log2(1)) = 1: the input already is the (only) output
	if (res_size == 1) return 0;

	GLWECiphertext* tmp_glwe  = new_glwe(glwe_ct->params);
	GLWECiphertext* tmp_glwe2 = new_glwe(glwe_ct->params);
	CHECK_ALLOC(tmp_glwe, "Temp memory alloc in trace expansion failed");
	CHECK_ALLOC(tmp_glwe2, "Temp memory alloc in trace expansion failed");

	// Step 0:
	glwegadget_automorphism(module, tmp_glwe, glwegadget_key_collection_get_key(auto_key_collection, nn + 1),
	                        results[0]);

	glwe_add(module, tmp_glwe2, results[0], tmp_glwe);

	glwe_sub(module, tmp_glwe, results[0], tmp_glwe);
	PolyBiv tmp_flattened = glwe_as_biv(tmp_glwe);
	pvda_biv_rotate(module, -1, &tmp_flattened, &tmp_flattened);
	glwe_normalize(module, results[1], tmp_glwe);
	glwe_normalize(module, results[0], tmp_glwe2);

	// Rest of the steps
	for (uint64_t p = 2; p < res_size; p *= 2)
	{
		int64_t auto_p = (int64_t)nn / p + 1;
		int64_t dist   = p;
		uint64_t b;
		for (b = 0; b < p && b + dist < res_size; ++b)
		{
			assert(b < res_size);
			GLWEAutomorphismKey* automorphism_key = glwegadget_key_collection_get_key(auto_key_collection, auto_p);
			CHECK_ALLOC(automorphism_key, "KSK retrieval failed in trace expand");
			glwegadget_automorphism(module, tmp_glwe, automorphism_key, results[b]);

			glwe_add(module, tmp_glwe2, results[b], tmp_glwe);

			glwe_sub(module, tmp_glwe, results[b], tmp_glwe);
			pvda_biv_rotate(module, -p, &tmp_flattened, &tmp_flattened);
			glwe_normalize(module, results[b + dist], tmp_glwe);
			glwe_normalize(module, results[b], tmp_glwe2);
		}
		for (; b < p; ++b)
		{
			assert(b < res_size);
			GLWEAutomorphismKey* automorphism_key = glwegadget_key_collection_get_key(auto_key_collection, auto_p);
			CHECK_ALLOC(automorphism_key, "KSK retrieval failed in trace expand");
			glwegadget_automorphism(module, tmp_glwe, automorphism_key, results[b]);

			glwe_add(module, tmp_glwe, results[b], tmp_glwe);

			glwe_normalize(module, results[b], tmp_glwe);
		}
	}

	status = 0;
cleanup:
	delete_glwe(tmp_glwe);
	delete_glwe(tmp_glwe2);
	return status;
}

int glwe_hom_trace(const PvdaBackend* module, GLWECiphertext* res, int enc_size, uint64_t pos,
                   const GLWECiphertext* glwe_ct, const GLWEAutomorphismKeyCollection* auto_key_collection)

{
	int status = -1;

	uint64_t nn = glwe_ct->params->nn;

	glwe_copy(res, glwe_ct);

	GLWECiphertext* tmp_glwe = new_glwe(glwe_ct->params);
	CHECK_ALLOC(tmp_glwe, "Temp memory alloc in trace expansion failed");

	PolyBiv tmp_flattened = glwe_as_biv(tmp_glwe);

	// Step 0:
	glwegadget_automorphism(module, tmp_glwe, glwegadget_key_collection_get_key(auto_key_collection, nn + 1), res);

	if (pos & 1)
	{
		glwe_sub(module, tmp_glwe, res, tmp_glwe);
		pvda_biv_rotate(module, -1, &tmp_flattened, &tmp_flattened);
	}
	else
		glwe_add(module, tmp_glwe, res, tmp_glwe);
	pos >>= 1;

	glwe_normalize(module, res, tmp_glwe);

	// Rest of the steps
	for (uint64_t p = 2; p < enc_size; p *= 2)
	{
		int64_t auto_p                = (int64_t)nn / p + 1;
		GLWEAutomorphismKey* automorphism_key = glwegadget_key_collection_get_key(auto_key_collection, auto_p);
		CHECK_ALLOC(automorphism_key, "KSK retrieval failed in trace expand");
		glwegadget_automorphism(module, tmp_glwe, automorphism_key, res);

		if (pos & 1)
		{
			glwe_sub(module, tmp_glwe, res, tmp_glwe);
			pvda_biv_rotate(module, -p, &tmp_flattened, &tmp_flattened);
		}
		else
			glwe_add(module, tmp_glwe, res, tmp_glwe);
		pos >>= 1;

		glwe_normalize(module, res, tmp_glwe);
	}

	status = 0;
cleanup:
	delete_glwe(tmp_glwe);
	return status;
}

int packed_glwegadget_trace_expand(const PvdaBackend* module, GLWEGadgetCiphertext** results, int res_size, int l_tilde,
                                   const GLWECiphertext* packed_glwegadget,
                                   const GLWEAutomorphismKeyCollection* auto_key_collection)

{
	int status = -1;
	// TODO: add assertion/case to check if result has l_tilde less than l_tilde itself
	GLWECiphertext** results_glwe = calloc((size_t)res_size * (size_t)l_tilde, sizeof(GLWECiphertext*));
	int64_t k                     = (int64_t)packed_glwegadget->params->k;
	CHECK_ALLOC(results_glwe, "Allocation failed in GLWEGadget trace expansion");

	/*
	 * Create dummy GLWECiphertext for the k'th GLWEs in each GGSW, that is, the ones that contain a
	 * m * 2^-jK.
	 * In other words, we are storing the results as GLWEGadgets inside the GGSWs by using only
	 * one every k GLWEs in a GGSW.
	 * That way, since we fill every k'th GLWE in a GGSW, to convert this "strided" GLWEGadget into a
	 * proper GGSW, it will suffice to generate the (-sk_i * m * 2^-jK) GLWEs that we are missing,
	 * which we can do by means of an external products with encryptions of -sk_i
	 */
	for (uint64_t prec_lvl = 1; prec_lvl <= l_tilde; ++prec_lvl)
	{
		for (uint64_t res_num = 0; res_num < res_size; ++res_num)
		{
			GLWECiphertext* tmp = malloc(sizeof(GLWECiphertext));
			CHECK_ALLOC(tmp, "Malloc failed in GGSW trace expansion");
			tmp->params                                       = results[res_num]->params->params_glwe;
			tmp->vec                                          = glwegadget_glwe_view(results[res_num], prec_lvl).vec;
			results_glwe[(prec_lvl - 1) * res_size + res_num] = tmp;
		}
	}

	CHECK_CALL(glwe_trace_expand(module, results_glwe, res_size * l_tilde, packed_glwegadget, auto_key_collection),
	           "glwegadget_trace_expand failed in a GGSW trace expansion");

	status = 0;
cleanup:
	if (results_glwe)
		for (uint64_t i = 0; i < res_size; ++i)
			for (uint64_t j = 0; j < l_tilde; ++j) free(results_glwe[i * l_tilde + j]);
	free(results_glwe);

	return status;
}

int packed_glwegadget_trace_expand_prepared_single(const PvdaBackend* module, GLWEGadgetCiphertextPrep* results,
                                                   const GLWEGadgetParams* params_glwegadget, int res_size, int l_tilde,
                                                   const GLWECiphertext* packed_glwegadget,
                                                   const GLWEAutomorphismKeyCollection* auto_key_collection)
{
	int status = -1;

	GLWEGadgetCiphertext* gadgets        = calloc((size_t)res_size, sizeof(GLWEGadgetCiphertext));
	GLWEGadgetCiphertext** gptrs         = calloc((size_t)res_size, sizeof(GLWEGadgetCiphertext*));
	GLWEGadgetCiphertext* results_unprep = new_glwegadget(results->params);
	CHECK_ALLOC(gadgets, "gadget views allocation failed in prepared glwegadget trace expansion");
	CHECK_ALLOC(gptrs, "gadget pointers allocation failed in prepared glwegadget trace expansion");
	CHECK_ALLOC(results_unprep, "unprepared gadget allocation failed in prepared glwegadget trace expansion");
	assert(results->params->l_tilde == res_size * params_glwegadget->l_tilde);
	for (int r = 0; r < res_size; ++r)
	{
		gadgets[r].params = params_glwegadget;
		gadgets[r].mat    = glwegadget_glwe_view(results_unprep, 1 + r * params_glwegadget->l_tilde).vec;
		gptrs[r]          = &gadgets[r];
	}

	CHECK_CALL(packed_glwegadget_trace_expand(module, gptrs, res_size, l_tilde, packed_glwegadget, auto_key_collection),
	           "GLWEGadget trace expansion failed");

	CHECK_CALL(glwegadget_prepare(module, results, results_unprep),
	           "GLWEGadget preparation failed in trace expansion");

	status = 0;
cleanup:
	delete_glwegadget(results_unprep);
	free(gptrs);
	free(gadgets);
	return status;
}

int packed_glwegadget_trace_expand_prepared(const PvdaBackend* module, GLWEGadgetCiphertextPrep** results, int res_size,
                                            int l_tilde, const GLWECiphertext* packed_glwegadget,
                                            const GLWEAutomorphismKeyCollection* auto_key_collection)
{
	int status = -1;

	GLWEGadgetCiphertext** gadgets = (GLWEGadgetCiphertext**)calloc(res_size, sizeof(GLWEGadgetCiphertext*));
	CHECK_ALLOC(gadgets, "unprepared gadget allocation failed in prepared glwegadget trace expansion");
	const GLWEGadgetParams* params_glwegadget = results[0]->params;
	for (int r = 0; r < res_size; ++r)
	{
		gadgets[r] = new_glwegadget(params_glwegadget);
		CHECK_ALLOC(gadgets[r], "GLWEGadget allocation failed in trace expansion");
	}

	CHECK_CALL(
	    packed_glwegadget_trace_expand(module, gadgets, res_size, l_tilde, packed_glwegadget, auto_key_collection),
	    "GLWEGadget trace expansion failed");

	for (int r = 0; r < res_size; ++r)
	{
		if (!results[r])
		{
			results[r] = new_glwegadget_prep(module, params_glwegadget);
			CHECK_ALLOC(results[r], "Prepared GLWEGadget allocation failed");
		}
		CHECK_CALL(glwegadget_prepare(module, results[r], gadgets[r]),
		           "GLWEGadget preparation failed in trace expansion");
		delete_glwegadget(gadgets[r]);
		gadgets[r] = NULL;  // The cleanup block deletes the remaining ones
	}

	free((void*)gadgets);
	return 0;
cleanup:
	if (gadgets)
	{
		for (int r = 0; r < res_size; ++r)
		{
			delete_glwegadget(gadgets[r]);
		}
	}
	free((void*)gadgets);
	return status;
}
