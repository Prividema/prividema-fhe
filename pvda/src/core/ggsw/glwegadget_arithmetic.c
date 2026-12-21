#include "glwegadget_arithmetic.h"

#include <assert.h>
#include <stdint.h>
#include <stdlib.h>
#include <string.h>

#include "adapter/backend_internal.h"
#include "common/error_internal.h"
#include "ggsw_params.h"
#include "glwegadget_ciphertext.h"
#include "glwegadget_key.h"
#include "pvda/adapter/backend.h"
#include "pvda/glwe/dft.h"
#include "pvda/glwe/glwe.h"
#include "pvda/glwe/params.h"
#include "pvda/glwe/sk.h"
#include "pvda/poly/biv.h"
#include "pvda/poly/univ.h"

int glwegadget_half_prod(const PvdaBackend* module, const PvdaGlweView* res,
                         const GLWEGadgetCiphertextPrep* glwegadget_prep_ct, const PvdaBivView* a)
{
	int status = -1;

	size_t nrows     = glwegadget_prep_ct->params->l_tilde;
	size_t ncols_in  = glwegadget_prep_ct->params->params_glwe->nb_limbs;
	size_t ncols_out = res->params.nb_limbs;

	PvdaGlweDft* glwe_dft = pvda_glwe_dft_new(module, &res->params);
	CHECK_ALLOC(glwe_dft, "Allocation failed in half-product");

	CHECK_CALL(pvdai_biv_vmp(module, glwe_dft->dft, ncols_out, a, glwegadget_prep_ct->mat, nrows, ncols_in, NULL),
	           "vmp apply failed in half product");

	CHECK_CALL(pvda_glwe_dft_to_coef(module, res, glwe_dft),
	           "conversion from GLWE DFT to coefs failed in GLWEGadget half product");
	status = 0;
cleanup:
	pvda_glwe_dft_free(glwe_dft);

	return status;
}

int glwegadget_half_prod_dft_to_dft(const PvdaBackend* module, PvdaGlweDft* res_dft,
                                    const GLWEGadgetCiphertextPrep* glwegadget_prep_ct, const PvdaBivDft* a_dft)
{
	int status = -1;

	size_t nrows     = glwegadget_prep_ct->params->l_tilde;
	size_t ncols_in  = glwegadget_prep_ct->params->params_glwe->nb_limbs;
	size_t ncols_out = res_dft->params.nb_limbs;

	CHECK_CALL(pvdai_biv_dft_vmp(module, res_dft->dft, ncols_out, a_dft, nrows, glwegadget_prep_ct->mat, nrows,
	                             ncols_in, NULL),
	           "vmp apply failed in half product");

	status = 0;
cleanup:
	return status;
}

int glwegadget_half_prod_prepared_to_dft(const PvdaBackend* module, PvdaGlweDft* res_dft,
                                         const GLWEGadgetCiphertextPrep* glwegadget_prep_ct, const PvdaBivPrep* a_prep)
{
	int status = -1;

	size_t nrows     = glwegadget_prep_ct->params->l_tilde;
	size_t ncols_in  = glwegadget_prep_ct->params->params_glwe->nb_limbs;
	size_t ncols_out = res_dft->params.nb_limbs;

	CHECK_CALL(pvdai_biv_prep_vmp(module, res_dft->dft, ncols_out, a_prep, nrows, glwegadget_prep_ct->mat, nrows,
	                              ncols_in, NULL),
	           "vmp apply failed in half product");

	status = 0;
cleanup:
	return status;
}

int glwe_ksk_generate(const PvdaBackend* module, GLWEKSK* glwe_ksk, const PvdaGlweSkPrep* new_key,
                      const PvdaGlweSkPrep* old_key, const PvdaNoise* noise)
{
	int status = -1;

	uint64_t k = new_key->k;

	GLWEGadgetCiphertext* glwegad_tmp = new_glwegadget(glwe_ksk->params);

	CHECK_ALLOC(glwegad_tmp, "GLWEGadget allocation failed in KSK preparation");

	for (uint64_t i = 0; i < k; ++i)
	{
		GLWEGadgetCiphertextPrep* gadget_ciph = glwe_ksk->enc_s[i];

		//GLWEGadget(sigma_p(sk_i))
		PvdaZnx old_i = pvda_glwe_sk_prep_get_coef(old_key, i);
		CHECK_CALL(glwegadget_secret_encrypt(module, glwegad_tmp, new_key, &old_i, noise),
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
                                   const PvdaGlweSkPrep* sk_prep, int automorphism_p, const PvdaNoise* noise)
{
	int status = -1;

	// Every pointer released at cleanup is set before the first jump to it
	GLWEGadgetCiphertext* glwegad_tmp = NULL;
	PvdaZnx* auto_sk_tmp              = NULL;

	if (!(automorphism_p & 1))
	{  //If automorphism_p is even
		RAISE_ERROR("Cannot prepare automorphism key for even p, operation is not well-defined");
	}

	uint64_t k  = sk_prep->k;
	uint64_t nn = sk_prep->nn;

	glwegad_tmp = new_glwegadget(automorphism_key->glwe_ksk->params);
	auto_sk_tmp = pvda_znx_new(automorphism_key->glwe_ksk->params->params_glwe->nn);

	CHECK_ALLOC(glwegad_tmp, "GLWEGadget allocation failed in automorphism key computation");
	CHECK_ALLOC(auto_sk_tmp, "Allocation failed in automorphism key computation");

	automorphism_key->automorphism_p = automorphism_p;

	for (uint64_t i = 0; i < k; ++i)
	{
		GLWEGadgetCiphertextPrep* gadget_ciph = automorphism_key->glwe_ksk->enc_s[i];

		//sigma_p (sk_i)
		PvdaZnx sk_i = pvda_glwe_sk_prep_get_coef(sk_prep, i);
		pvdai_znx_automorphism(module, auto_sk_tmp, &sk_i, automorphism_p);

		for (uint64_t j = 0; j < nn; ++j)
		{
			auto_sk_tmp->ptr[j] = -auto_sk_tmp->ptr[j];
		}

		//GLWEGadget(sigma_p(sk_i))
		CHECK_CALL(glwegadget_secret_encrypt(module, glwegad_tmp, sk_prep, auto_sk_tmp, noise),
		           "GLWEGadget encryption failed in automorphism key computation");
		CHECK_CALL(glwegadget_prepare(module, gadget_ciph, glwegad_tmp),
		           "GLWEGadget preparation failed in automorphism key computation");
	}

	status = 0;
cleanup:
	delete_glwegadget(glwegad_tmp);
	pvda_znx_free(auto_sk_tmp);
	return status;
}

int glwegadget_automorphism(const PvdaBackend* module, const PvdaGlweView* res,
                            const GLWEAutomorphismKey* automorphism_key, const PvdaGlweView* glwe)
{
	int status = -1;

	uint64_t k             = res->params.k;
	size_t nrows           = automorphism_key->glwe_ksk->params->l_tilde;
	uint64_t l_b_result    = res->params.nb_limbs_body;
	int64_t automorphism_p = automorphism_key->automorphism_p;

	// This is the maximum internal precision of the result.
	// It is the maximum of the input b precision and the number of columns (GLWEGadget l_tilde precision) in the
	// key-switching key
	uint64_t biv_l = l_b_result > nrows ? l_b_result : nrows;
	if (k == 1)
	{
		PvdaBiv* auto_tmp = pvda_biv_new(module, biv_l, res->params.log2_base);
		CHECK_ALLOC(auto_tmp, "Allocation failed in automorphism");

		// auto_tmp = auto_p(a)
		PvdaBivView a = pvda_glwe_get_poly(glwe, 0);
		pvda_biv_automorphism(module, &auto_tmp->v, &a, automorphism_p);

		// result = halfProd(C_auto(-s), auto(a)) = -halfProd(C_auto(s), a)
		CHECK_CALL(glwegadget_half_prod(module, res, automorphism_key->glwe_ksk->enc_s[0], &auto_tmp->v),
		           "half product in automorphism failed");

		// auto_tmp = auto_p(b)
		PvdaBivView b = pvda_glwe_get_poly(glwe, k);
		pvda_biv_automorphism(module, &auto_tmp->v, &b, automorphism_p);

		// result += auto_tmp ==> result = -halfProd(c_auto(s), auto(a)) + (0, auto(b))
		PvdaBivView result_b = pvda_glwe_get_poly(res, k);
		pvda_biv_add(module, &result_b, &result_b, &auto_tmp->v);

		status = 0;
	cleanup:
		pvda_biv_free(auto_tmp);
	}
	else
	{
		PvdaBiv* auto_tmp  = pvda_biv_new(module, biv_l, res->params.log2_base);
		PvdaGlwe* glwe_tmp = pvda_glwe_new(module, &res->params);

		CHECK_ALLOC_LABEL(auto_tmp, "Allocation failed in automorphism", cleanup2);
		CHECK_ALLOC_LABEL(glwe_tmp, "GLWE allocation failed in automorphism", cleanup2);

		// auto_tmp = auto_p(a_0)
		PvdaBivView a_0 = pvda_glwe_get_poly(glwe, 0);
		pvda_biv_automorphism(module, &auto_tmp->v, &a_0, automorphism_p);

		// result = halfProd(C_auto(-s_0), auto(a_0))
		CHECK_CALL_LABEL(glwegadget_half_prod(module, res, automorphism_key->glwe_ksk->enc_s[0], &auto_tmp->v),
		                 "half product in automorphism failed", cleanup2);

		for (uint64_t i = 1; i < k; ++i)
		{
			// auto_tmp = auto_p(a_i)
			PvdaBivView a_i = pvda_glwe_get_poly(glwe, i);
			pvda_biv_automorphism(module, &auto_tmp->v, &a_i, automorphism_p);

			// result = halfProd(C_auto(-s_i), auto(a_i)) = -halfProd(C_auto(s_i), a_i)
			CHECK_CALL_LABEL(
			    glwegadget_half_prod(module, &glwe_tmp->v, automorphism_key->glwe_ksk->enc_s[i], &auto_tmp->v),
			    "half product in automorphism failed", cleanup2);

			pvda_glwe_add(module, res, res, &glwe_tmp->v);
		}

		// auto_tmp = auto_p(b)
		PvdaBivView b = pvda_glwe_get_poly(glwe, k);
		pvda_biv_automorphism(module, &auto_tmp->v, &b, automorphism_p);

		// result += auto_tmp ==> result = -sum_i(halfProd(c_auto(s), auto(a_i))) + (0, auto(b))
		PvdaBivView result_b = pvda_glwe_get_poly(res, k);
		pvda_biv_add(module, &result_b, &result_b, &auto_tmp->v);
		status = 0;
	cleanup2:
		pvda_biv_free(auto_tmp);
		pvda_glwe_free(glwe_tmp);
	}

	return status;
}

int glwe_to_glwe_keyswitch(const PvdaBackend* module, const PvdaGlweView* res, const GLWEKSK* glwe_ksk,
                           const PvdaGlweView* glwe_ct)
{
	int status = -1;

	uint64_t k = res->params.k;

	if (k == 1)
	{
		PvdaBivView a = pvda_glwe_get_poly(glwe_ct, 0);
		//result = GLWE_k(k_new) \hp a
		//result = C_k(k_new) \hp a
		CHECK_CALL(glwegadget_half_prod(module, res, glwe_ksk->enc_s[0], &a), "half product in automorphism failed");

		// result = - (C_k(k_new) \hp a)
		pvda_glwe_neg(module, res, res);

		PvdaBivView b        = pvda_glwe_get_poly(glwe_ct, k);
		PvdaBivView result_b = pvda_glwe_get_poly(res, k);
		//result = (0, b) - result = (0, b) - (C_k(k_new) \hp a)
		pvda_biv_add(module, &result_b, &result_b, &b);

		status = 0;
	cleanup:;
	}
	else
	{
		PvdaGlwe* glwe_tmp = pvda_glwe_new(module, &res->params);

		CHECK_ALLOC_LABEL(glwe_tmp, "GLWE allocation failed in automorphism", cleanup2);

		PvdaBivView a_0 = pvda_glwe_get_poly(glwe_ct, 0);

		//result = GLWE_k(k_new[0]) \hp a_0
		//result = C_k(k_new[0]) \hp a_0
		CHECK_CALL_LABEL(glwegadget_half_prod(module, res, glwe_ksk->enc_s[0], &a_0),
		                 "half product in automorphism failed", cleanup2);

		for (uint64_t i = 1; i < k; ++i)
		{
			PvdaBivView a_i = pvda_glwe_get_poly(glwe_ct, i);

			//result += C_k(k_new[i]) \hp a_i
			//result = sum_{j=0}^{j=i} (C_k(k_new[j]) \hp a_j) (LOOP INVARIANT)
			CHECK_CALL_LABEL(glwegadget_half_prod(module, &glwe_tmp->v, glwe_ksk->enc_s[i], &a_i),
			                 "half product in automorphism failed", cleanup2);

			pvda_glwe_add(module, res, res, &glwe_tmp->v);
		}

		//result = -sum_{j=0}^{j=k-1} (C_k(k_new[j]) \hp a_j)
		pvda_glwe_neg(module, res, res);

		PvdaBivView b        = pvda_glwe_get_poly(glwe_ct, k);
		PvdaBivView result_b = pvda_glwe_get_poly(res, k);
		pvda_biv_add(module, &result_b, &result_b, &b);
		status = 0;
	cleanup2:
		pvda_glwe_free(glwe_tmp);
	}

	return status;
}

int glwe_trace_expand(const PvdaBackend* module, const PvdaGlweView* results, int res_size, const PvdaGlweView* glwe_ct,
                      const GLWEAutomorphismKeyCollection* auto_key_collection)
{
	int status = -1;

	uint64_t nn = glwe_ct->params.nn;

	status = pvda_glwe_copy(module, &results[0], glwe_ct);
	if (status != 0) return status;
	status = -1;

	// m = 2^ceil(log2(1)) = 1: the input already is the (only) output
	if (res_size == 1) return 0;

	PvdaGlwe* tmp_glwe  = pvda_glwe_new(module, &glwe_ct->params);
	PvdaGlwe* tmp_glwe2 = pvda_glwe_new(module, &glwe_ct->params);
	CHECK_ALLOC(tmp_glwe, "Temp memory alloc in trace expansion failed");
	CHECK_ALLOC(tmp_glwe2, "Temp memory alloc in trace expansion failed");

	// Step 0:
	glwegadget_automorphism(module, &tmp_glwe->v, glwegadget_key_collection_get_key(auto_key_collection, nn + 1),
	                        &results[0]);

	pvda_glwe_add(module, &tmp_glwe2->v, &results[0], &tmp_glwe->v);

	pvda_glwe_sub(module, &tmp_glwe->v, &results[0], &tmp_glwe->v);
	PvdaBivView tmp_flattened = pvda_glwe_get_biv(&tmp_glwe->v);
	pvdai_biv_rotate(module, &tmp_flattened, &tmp_flattened, -1);
	pvda_glwe_normalize(module, &results[1], &tmp_glwe->v);
	pvda_glwe_normalize(module, &results[0], &tmp_glwe2->v);

	// Rest of the steps
	for (uint64_t p = 2; p < (uint64_t)res_size; p *= 2)
	{
		int64_t auto_p = (int64_t)nn / p + 1;
		uint64_t dist  = p;
		uint64_t b;
		for (b = 0; b < p && b + dist < (uint64_t)res_size; ++b)
		{
			assert(b < (uint64_t)res_size);
			GLWEAutomorphismKey* automorphism_key = glwegadget_key_collection_get_key(auto_key_collection, auto_p);
			CHECK_ALLOC(automorphism_key, "KSK retrieval failed in trace expand");
			glwegadget_automorphism(module, &tmp_glwe->v, automorphism_key, &results[b]);

			pvda_glwe_add(module, &tmp_glwe2->v, &results[b], &tmp_glwe->v);

			pvda_glwe_sub(module, &tmp_glwe->v, &results[b], &tmp_glwe->v);
			pvdai_biv_rotate(module, &tmp_flattened, &tmp_flattened, -(int64_t)p);
			pvda_glwe_normalize(module, &results[b + dist], &tmp_glwe->v);
			pvda_glwe_normalize(module, &results[b], &tmp_glwe2->v);
		}
		for (; b < p; ++b)
		{
			assert(b < (uint64_t)res_size);
			GLWEAutomorphismKey* automorphism_key = glwegadget_key_collection_get_key(auto_key_collection, auto_p);
			CHECK_ALLOC(automorphism_key, "KSK retrieval failed in trace expand");
			glwegadget_automorphism(module, &tmp_glwe->v, automorphism_key, &results[b]);

			pvda_glwe_add(module, &tmp_glwe->v, &results[b], &tmp_glwe->v);

			pvda_glwe_normalize(module, &results[b], &tmp_glwe->v);
		}
	}

	status = 0;
cleanup:
	pvda_glwe_free(tmp_glwe);
	pvda_glwe_free(tmp_glwe2);
	return status;
}

int glwe_hom_trace(const PvdaBackend* module, const PvdaGlweView* res, int enc_size, uint64_t pos,
                   const PvdaGlweView* glwe_ct, const GLWEAutomorphismKeyCollection* auto_key_collection)

{
	int status = -1;

	uint64_t nn = glwe_ct->params.nn;

	status = pvda_glwe_copy(module, res, glwe_ct);
	if (status != 0) return status;
	status = -1;

	PvdaGlwe* tmp_glwe = pvda_glwe_new(module, &glwe_ct->params);
	CHECK_ALLOC(tmp_glwe, "Temp memory alloc in trace expansion failed");

	PvdaBivView tmp_flattened = pvda_glwe_get_biv(&tmp_glwe->v);

	// Step 0:
	glwegadget_automorphism(module, &tmp_glwe->v, glwegadget_key_collection_get_key(auto_key_collection, nn + 1), res);

	if (pos & 1)
	{
		pvda_glwe_sub(module, &tmp_glwe->v, res, &tmp_glwe->v);
		pvdai_biv_rotate(module, &tmp_flattened, &tmp_flattened, -1);
	}
	else
		pvda_glwe_add(module, &tmp_glwe->v, res, &tmp_glwe->v);
	pos >>= 1;

	pvda_glwe_normalize(module, res, &tmp_glwe->v);

	// Rest of the steps
	for (uint64_t p = 2; p < (uint64_t)enc_size; p *= 2)
	{
		int64_t auto_p                        = (int64_t)nn / p + 1;
		GLWEAutomorphismKey* automorphism_key = glwegadget_key_collection_get_key(auto_key_collection, auto_p);
		CHECK_ALLOC(automorphism_key, "KSK retrieval failed in trace expand");
		glwegadget_automorphism(module, &tmp_glwe->v, automorphism_key, res);

		if (pos & 1)
		{
			pvda_glwe_sub(module, &tmp_glwe->v, res, &tmp_glwe->v);
			pvdai_biv_rotate(module, &tmp_flattened, &tmp_flattened, -(int64_t)p);
		}
		else
			pvda_glwe_add(module, &tmp_glwe->v, res, &tmp_glwe->v);
		pos >>= 1;

		pvda_glwe_normalize(module, res, &tmp_glwe->v);
	}

	status = 0;
cleanup:
	pvda_glwe_free(tmp_glwe);
	return status;
}

int packed_glwegadget_trace_expand(const PvdaBackend* module, GLWEGadgetCiphertext** results, int res_size, int l_tilde,
                                   const PvdaGlweView* packed_glwegadget,
                                   const GLWEAutomorphismKeyCollection* auto_key_collection)

{
	int status = -1;
	// TODO: add assertion/case to check if result has l_tilde less than l_tilde itself
	PvdaGlweView* results_glwe = calloc((size_t)res_size * (size_t)l_tilde, sizeof(PvdaGlweView));
	CHECK_ALLOC(results_glwe, "Allocation failed in GLWEGadget trace expansion");

	/*
	 * Create dummy PvdaGlweView for the k'th GLWEs in each GGSW, that is, the ones that contain a
	 * m * 2^-jK.
	 * In other words, we are storing the results as GLWEGadgets inside the GGSWs by using only
	 * one every k GLWEs in a GGSW.
	 * That way, since we fill every k'th GLWE in a GGSW, to convert this "strided" GLWEGadget into a
	 * proper GGSW, it will suffice to generate the (-sk_i * m * 2^-jK) GLWEs that we are missing,
	 * which we can do by means of an external products with encryptions of -sk_i
	 */
	for (int prec_lvl = 1; prec_lvl <= l_tilde; ++prec_lvl)
	{
		for (int res_num = 0; res_num < res_size; ++res_num)
		{
			results_glwe[(prec_lvl - 1) * res_size + res_num] = glwegadget_glwe_view(results[res_num], prec_lvl);
		}
	}

	CHECK_CALL(glwe_trace_expand(module, results_glwe, res_size * l_tilde, packed_glwegadget, auto_key_collection),
	           "glwegadget_trace_expand failed in a GGSW trace expansion");

	status = 0;
cleanup:
	free(results_glwe);

	return status;
}

int packed_glwegadget_trace_expand_prepared_single(const PvdaBackend* module, GLWEGadgetCiphertextPrep* results,
                                                   const GLWEGadgetParams* params_glwegadget, int res_size, int l_tilde,
                                                   const PvdaGlweView* packed_glwegadget,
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
		gadgets[r].mat    = glwegadget_glwe_view(results_unprep, 1 + r * params_glwegadget->l_tilde).ptr;
		gptrs[r]          = &gadgets[r];
	}

	CHECK_CALL(packed_glwegadget_trace_expand(module, gptrs, res_size, l_tilde, packed_glwegadget, auto_key_collection),
	           "GLWEGadget trace expansion failed");

	CHECK_CALL(glwegadget_prepare(module, results, results_unprep), "GLWEGadget preparation failed in trace expansion");

	status = 0;
cleanup:
	delete_glwegadget(results_unprep);
	free(gptrs);
	free(gadgets);
	return status;
}

int packed_glwegadget_trace_expand_prepared(const PvdaBackend* module, GLWEGadgetCiphertextPrep** results, int res_size,
                                            int l_tilde, const PvdaGlweView* packed_glwegadget,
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
