

#include <float.h>
#include <stdint.h>
#include <stdlib.h>
#include <string.h>

#include "adapter/backend_internal.h"
#include "common/error_internal.h"
#include "common/math_internal.h"
#include "ggsw_arithmetic.h"
#include "ggsw_ciphertext.h"
#include "ggsw_params.h"
#include "ggsw_utils.h"
#include "glwegadget_arithmetic.h"
#include "glwegadget_ciphertext.h"
#include "glwegadget_key.h"
#include "glwegadget_utils.h"
#include "pvda/glwe/glwe.h"
#include "pvda/glwe/params.h"
#include "pvda/glwe/sk.h"
#include "pvda/poly/biv.h"
#include "pvda/poly/sample.h"
#include "pvda/poly/univ.h"
#include "pvda_test.h"
#include "test_utils.h"

PvdaTestParamTable trace_params_fn(void)
{
	static PvdaTstParams default_params[] = {
	    {.nn                        = 1024,
		 .k                         = 1,
		 .kappa                     = 4,
		 .nb_limbs                  = 8l * 2,
		 .ciphertext_nb_limbs_tilde = 8l * 2,
		 .sigma                     = 0},  // toy params, let default sigma
	    {.nn                        = 1024,
		 .k                         = 4,
		 .kappa                     = 8,
		 .nb_limbs                  = 9l * 5,
		 .ciphertext_nb_limbs_tilde = 9l * 5,
		 .sigma                     = 0},  // k > 1 params
	    {.nn                        = 1024,
		 .k                         = 4,
		 .kappa                     = 8,
		 .nb_limbs                  = 9l * 5 - 1,
		 .ciphertext_nb_limbs_tilde = 9l * 5 - 1,
		 .sigma                     = 0},  // k > 1 l_a != l_b params
	    {.nn                        = 1024,
		 .k                         = 4,
		 .kappa                     = 8,
		 .nb_limbs                  = 12l * 5,
		 .ciphertext_nb_limbs_tilde = 12l * 5,
		 .sigma                     = 0},  // k > 1 l_a != l_b params

	};

	return PVDA_TEST_PARAMS(default_params);
}

PVDA_TEST_P(trace_expand, no_noise, PvdaTstParams, trace_params_fn)
{
	INIT_PVDA_PARAMS_GGSWGAD(param);

	noise.sigma = 0;

	PvdaGlweSk* sk          = pvda_glwe_sk_new(params_glwe);
	PvdaGlweSkPrep* sk_prep = pvda_glwe_sk_prep_new(module, params_glwe);

	PvdaRnx* m_univ_rnx     = pvda_rnx_new(params_glwe->nn);
	PvdaRnx* tmp_rnx        = pvda_rnx_new(params_glwe->nn);
	PvdaTnx* m_expected_tnx = pvda_tnx_new(params_glwe->nn);
	PvdaRnx* m_observed_rnx = pvda_rnx_new(params_glwe->nn);
	PvdaBiv* biv_tmp        = pvda_biv_new(module, params_glwe->nb_limbs_mask, params_glwe->log2_base);
	PvdaGlwe* glwe_ct       = pvda_glwe_new(module, params_glwe);

	pvda_glwe_sk_sample_uniform(pvda_test_rng(module), sk, 1);
	pvda_glwe_sk_prepare(module, sk_prep, sk);

	int bundled[] = {2, 4, 3, 5, 14, params_glwe->nn, params_glwe->nn - 1};

	GLWEAutomorphismKeyCollection* auto_key_collection = new_automorphism_key_collection(2 * params_glwe->nn);

	for (uint64_t i = 1; (1ULL << i) <= params_glwe->nn; ++i)
	{
		int64_t p                             = (int64_t)params_glwe->nn / (1LL << (i - 1)) + 1;
		GLWEAutomorphismKey* automorphism_key = new_automorphism_key(module, params_glwegadget);
		glwe_automorphism_key_generate(module, automorphism_key, sk_prep, p, &noise);
		glwegadget_key_collection_put_key(auto_key_collection, automorphism_key, p);
	}
	for (size_t bi = 0; bi < sizeof(bundled) / sizeof(bundled[0]); ++bi)
	{
		int bund = bundled[bi];

		memset(m_univ_rnx->ptr, 0, m_univ_rnx->nn * sizeof(*m_univ_rnx->ptr));

		// Get the message in univariate RnX form for expected result
		rnx_random_vec(module, tmp_rnx, params_glwe);
		for (int i = 0; i < bund; ++i) m_univ_rnx->ptr[i] = tmp_rnx->ptr[i];

		pvda_test_glwe_encrypt_rnx(module, &glwe_ct->v, sk_prep, m_univ_rnx, &noise);

		PvdaGlwe** results  = calloc(bund, sizeof(PvdaGlwe*));
		PvdaGlweView* views = calloc(bund, sizeof(PvdaGlweView));
		for (int i = 0; i < bund; ++i)
		{
			results[i] = pvda_glwe_new(module, params_glwe);
			views[i]   = results[i]->v;
		}

		glwe_trace_expand(module, views, bund, &glwe_ct->v, auto_key_collection);

		for (int i = 0; i < bund; ++i)
		{
			pvda_glwe_decrypt(module, &biv_tmp->v, sk_prep, &results[i]->v);
			pvda_biv_to_rnx(module, m_observed_rnx, &biv_tmp->v, 0);
			int64_t factor  = 1l << (pvdai_u64_get_log2_ceil(bund));
			double expected = factor * m_univ_rnx->ptr[i];
			double actual   = m_observed_rnx->ptr[0];
			PVDA_ASSERT(PVDA_LT(dbl, pvdai_rnx_get_torus_distance(expected, actual), 0.001));
			for (uint64_t p = 1; p < params_glwe->nn; ++p)
			{
				PVDA_ASSERT(PVDA_LT(dbl, pvdai_rnx_get_torus_distance(0, m_observed_rnx->ptr[p]), 0.001));
			}
			pvda_glwe_free(results[i]);
		}
		free(views);
		free(results);
	}

	delete_automorphism_key_collection(auto_key_collection, 1);

	pvda_glwe_sk_free(sk);
	pvda_glwe_sk_prep_free(sk_prep);

	pvda_biv_free(biv_tmp);
	pvda_rnx_free(tmp_rnx);
	pvda_rnx_free(m_univ_rnx);
	pvda_rnx_free(m_observed_rnx);
	pvda_tnx_free(m_expected_tnx);
	pvda_glwe_free(glwe_ct);

	DELETE_PVDA_PARAMS_GGSWGAD;
}

PVDA_TEST_P(hom_expand, no_noise, PvdaTstParams, trace_params_fn)
{
	INIT_PVDA_PARAMS_GGSWGAD(param);

	noise.sigma = 0;

	PvdaGlweSk* sk          = pvda_glwe_sk_new(params_glwe);
	PvdaGlweSkPrep* sk_prep = pvda_glwe_sk_prep_new(module, params_glwe);

	PvdaRnx* m_univ_rnx     = pvda_rnx_new(params_glwe->nn);
	PvdaRnx* tmp_rnx        = pvda_rnx_new(params_glwe->nn);
	PvdaTnx* m_expected_tnx = pvda_tnx_new(params_glwe->nn);
	PvdaRnx* m_observed_rnx = pvda_rnx_new(params_glwe->nn);
	PvdaBiv* biv_tmp        = pvda_biv_new(module, params_glwe->nb_limbs_mask, params_glwe->log2_base);
	PvdaGlwe* glwe_ct       = pvda_glwe_new(module, params_glwe);

	pvda_glwe_sk_sample_uniform(pvda_test_rng(module), sk, 1);
	pvda_glwe_sk_prepare(module, sk_prep, sk);

	int bundled[] = {2, 4, 3, 5, 14, params_glwe->nn, params_glwe->nn - 1};

	GLWEAutomorphismKeyCollection* auto_key_collection = new_automorphism_key_collection(2 * params_glwe->nn);

	for (uint64_t i = 1; (1ULL << i) <= params_glwe->nn; ++i)
	{
		int64_t p                             = (int64_t)params_glwe->nn / (1LL << (i - 1)) + 1;
		GLWEAutomorphismKey* automorphism_key = new_automorphism_key(module, params_glwegadget);
		glwe_automorphism_key_generate(module, automorphism_key, sk_prep, p, &noise);
		glwegadget_key_collection_put_key(auto_key_collection, automorphism_key, p);
	}
	for (size_t bi = 0; bi < sizeof(bundled) / sizeof(bundled[0]); ++bi)
	{
		int bund = bundled[bi];

		memset(m_univ_rnx->ptr, 0, m_univ_rnx->nn * sizeof(*m_univ_rnx->ptr));

		// Get the message in univariate RnX form for expected result
		rnx_random_vec(module, tmp_rnx, params_glwe);
		for (int i = 0; i < bund; ++i) m_univ_rnx->ptr[i] = tmp_rnx->ptr[i];

		pvda_test_glwe_encrypt_rnx(module, &glwe_ct->v, sk_prep, m_univ_rnx, &noise);

		PvdaGlwe** results = calloc(bund, sizeof(const PvdaGlweView*));
		for (int i = 0; i < bund; ++i)
		{
			results[i] = pvda_glwe_new(module, params_glwe);
		}

		for (int i = 0; i < bund && i < 64; ++i)
			glwe_hom_trace(module, &results[i]->v, bund, i, &glwe_ct->v, auto_key_collection);

		for (int i = 0; i < bund && i < 64; ++i)
		{
			pvda_glwe_decrypt(module, &biv_tmp->v, sk_prep, &results[i]->v);
			pvda_biv_to_rnx(module, m_observed_rnx, &biv_tmp->v, 0);
			int64_t factor  = 1l << (pvdai_u64_get_log2_ceil(bund));
			double expected = factor * m_univ_rnx->ptr[i];
			double actual   = m_observed_rnx->ptr[0];
			PVDA_ASSERT(PVDA_LT(dbl, pvdai_rnx_get_torus_distance(expected, actual), 0.001));
			for (uint64_t p = 1; p < params_glwe->nn; ++p)
			{
				PVDA_ASSERT(PVDA_LT(dbl, pvdai_rnx_get_torus_distance(0, m_observed_rnx->ptr[p]), 0.001));
			}
		}
		for (int i = 0; i < bund; ++i) pvda_glwe_free(results[i]);
		free(results);
	}

	delete_automorphism_key_collection(auto_key_collection, 1);

	pvda_glwe_sk_free(sk);
	pvda_glwe_sk_prep_free(sk_prep);

	pvda_biv_free(biv_tmp);
	pvda_rnx_free(tmp_rnx);
	pvda_rnx_free(m_univ_rnx);
	pvda_rnx_free(m_observed_rnx);
	pvda_tnx_free(m_expected_tnx);
	pvda_glwe_free(glwe_ct);

	DELETE_PVDA_PARAMS_GGSWGAD;
}

PvdaTestParamTable trace_params2_fn(void)
{
	static PvdaTstParams default_params[] = {
	    {.nn                        = 1024,
		 .k                         = 1,
		 .kappa                     = 4,
		 .nb_limbs                  = 8l * 2,
		 .ciphertext_nb_limbs_tilde = 8l * 2,
		 .sigma                     = 0},  // toy params, let default sigma
	    {.nn                        = 1024,
		 .k                         = 4,
		 .kappa                     = 8,
		 .nb_limbs                  = 9l * 5,
		 .ciphertext_nb_limbs_tilde = 9l * 5,
		 .sigma                     = 0},  // k > 1 params
	    {.nn                        = 256,
		 .k                         = 1,
		 .kappa                     = 19,
		 .nb_limbs                  = 15l * 2,
		 .ciphertext_nb_limbs_tilde = 15l * 2,
		 .sigma                     = 0},  // k > 1 params

	    {.nn                        = 1024,
		 .k                         = 4,
		 .kappa                     = 8,
		 .nb_limbs                  = 9l * 5 - 1,
		 .ciphertext_nb_limbs_tilde = 9l * 5,
		 .sigma                     = 0},  // k > 1 l_a != l_b params

	};

	return PVDA_TEST_PARAMS(default_params);
}

PVDA_TEST_P(ggsw_trace_expand, no_noise, PvdaTstParams, trace_params2_fn)
{
	INIT_PVDA_PARAMS_GGSWGAD(param);

	noise.sigma                = 0;
	double max_err_length      = 0.001;
	double critical_err_length = 0.001;

	uint64_t k  = params_glwe->k;
	uint64_t nn = params_glwe->nn;

	PvdaGlweSk* sk          = pvda_glwe_sk_new(params_glwe);
	PvdaGlweSkPrep* sk_prep = pvda_glwe_sk_prep_new(module, params_glwe);

	PvdaZnx* m_univ   = pvda_znx_new(params_glwe->nn);
	PvdaGlwe* glwe_ct = pvda_glwe_new(module, params_glwe);

	pvda_glwe_sk_sample_uniform(pvda_test_rng(module), sk, 1);
	pvda_glwe_sk_prepare(module, sk_prep, sk);

	int bundled[] = {2, 4, 3, 5, 14, 1};

	GLWEAutomorphismKeyCollection* auto_key_collection = new_automorphism_key_collection(2 * params_glwe->nn);

	for (uint64_t i = 1; (1ULL << i) <= params_glwe->nn; ++i)
	{
		int64_t p                             = (int64_t)params_glwe->nn / (1LL << (i - 1)) + 1;
		GLWEAutomorphismKey* automorphism_key = new_automorphism_key(module, params_glwegadget);
		glwe_automorphism_key_generate(module, automorphism_key, sk_prep, p, &noise);
		glwegadget_key_collection_put_key(auto_key_collection, automorphism_key, p);
	}

	GGSWCiphertextPrep** ggsw_ksks = calloc(k, sizeof(GGSWCiphertext*));
	GGSWCiphertext* ggsw_tmp       = new_ggsw(params_ggsw);
	PvdaZnx* neg_sk_i              = pvda_znx_new(params_glwe->nn);
	for (uint64_t i = 0; i < k; ++i)
	{
		ggsw_ksks[i] = new_ggsw_prep(module, params_ggsw);
		for (uint64_t p = 0; p < nn; ++p)
		{
			neg_sk_i->ptr[p] = -sk_prep->coefs[i * params_glwe->nn + p];
		}
		ggsw_secret_encrypt(module, ggsw_tmp, sk_prep, neg_sk_i, &noise);
		ggsw_prepare(module, ggsw_ksks[i], ggsw_tmp);
	}
	pvda_znx_free(neg_sk_i);
	delete_ggsw(ggsw_tmp);

	for (size_t bi = 0; bi < sizeof(bundled) / sizeof(bundled[0]); ++bi)
	{
		int bund = bundled[bi];

		memset(m_univ->ptr, 0, m_univ->nn * sizeof(*m_univ->ptr));

		// Get the message in univariate RnX form for expected result
		pvda_znx_sample_uniform_pow2(pvda_test_rng(module), m_univ, 1);

		glwegadget_packed_secret_encrypt(module, &glwe_ct->v, params_glwegadget, sk_prep, m_univ, bund, &noise);

		GGSWCiphertext** results = calloc(bund, sizeof(GGSWCiphertext*));
		for (int i = 0; i < bund; ++i)
		{
			results[i] = new_ggsw(params_ggsw);
		}

		packed_glwegadget_trace_expand_ggsw(module, results, bund, params_glwegadget->l_tilde, &glwe_ct->v,
		                                    auto_key_collection, (const GGSWCiphertextPrep**)ggsw_ksks);

		PvdaZnx* expected_b = pvda_znx_new(params_glwe->nn);
		for (int b = 0; b < bund; ++b)
		{
			memset(expected_b->ptr, 0, expected_b->nn * sizeof(*expected_b->ptr));
			expected_b->ptr[0] = m_univ->ptr[b];
			check_ggsw(module, results[b], sk_prep, expected_b, max_err_length, critical_err_length);
		}
		pvda_znx_free(expected_b);
		for (int i = 0; i < bund; ++i) delete_ggsw(results[i]);
		free(results);
	}

	for (uint64_t i = 0; i < k; ++i) delete_ggsw_prep(ggsw_ksks[i]);
	free(ggsw_ksks);
	pvda_znx_free(m_univ);
	delete_automorphism_key_collection(auto_key_collection, 1);

	pvda_glwe_sk_free(sk);
	pvda_glwe_sk_prep_free(sk_prep);

	pvda_glwe_free(glwe_ct);

	DELETE_PVDA_PARAMS_GGSWGAD;
}

PVDA_TEST_P(glwegad2_trace_expand, normal, PvdaTstParams, trace_params_fn)
{
	INIT_PVDA_PARAMS_GGSWGAD(param);

	double max_err_length      = 0.001;
	double critical_err_length = 0.001;

	uint64_t k  = params_glwe->k;
	uint64_t nn = params_glwe->nn;

	PvdaGlweSk* sk          = pvda_glwe_sk_new(params_glwe);
	PvdaGlweSkPrep* sk_prep = pvda_glwe_sk_prep_new(module, params_glwe);

	PvdaZnx* m_univ   = pvda_znx_new(params_glwe->nn);
	PvdaGlwe* glwe_ct = pvda_glwe_new(module, params_glwe);

	pvda_glwe_sk_sample_uniform(pvda_test_rng(module), sk, 1);
	pvda_glwe_sk_prepare(module, sk_prep, sk);

	int bundled[] = {2, 4, 3, 5, 14, 1};

	GLWEAutomorphismKeyCollection* auto_key_collection = new_automorphism_key_collection(2 * params_glwe->nn);

	for (uint64_t i = 1; (1ULL << i) <= params_glwe->nn; ++i)
	{
		int64_t p                             = (int64_t)params_glwe->nn / (1LL << (i - 1)) + 1;
		GLWEAutomorphismKey* automorphism_key = new_automorphism_key(module, params_glwegadget);
		glwe_automorphism_key_generate(module, automorphism_key, sk_prep, p, &noise);
		glwegadget_key_collection_put_key(auto_key_collection, automorphism_key, p);
	}

	GGSWCiphertext** ggsw_ksks = calloc(k, sizeof(GGSWCiphertext*));
	PvdaZnx* neg_sk_i          = pvda_znx_new(params_glwe->nn);
	for (uint64_t i = 0; i < k; ++i)
	{
		ggsw_ksks[i] = new_ggsw(params_ggsw);
		for (uint64_t p = 0; p < nn; ++p)
		{
			neg_sk_i->ptr[p] = -sk_prep->coefs[i * params_glwe->nn + p];
		}
		ggsw_secret_encrypt(module, ggsw_ksks[i], sk_prep, neg_sk_i, &noise);
	}
	pvda_znx_free(neg_sk_i);

	for (size_t bi = 0; bi < sizeof(bundled) / sizeof(bundled[0]); ++bi)
	{
		int bund = bundled[bi];

		memset(m_univ->ptr, 0, m_univ->nn * sizeof(*m_univ->ptr));

		// Get the message in univariate RnX form for expected result
		pvda_znx_sample_uniform_pow2(pvda_test_rng(module), m_univ, 1);

		glwegadget_packed_secret_encrypt(module, &glwe_ct->v, params_glwegadget, sk_prep, m_univ, bund, &noise);

		GLWEGadgetCiphertext** results = calloc(bund, sizeof(GGSWCiphertext*));
		for (int i = 0; i < bund; ++i)
		{
			results[i] = new_glwegadget(params_glwegadget);
		}

		packed_glwegadget_trace_expand(module, results, bund, params_glwegadget->l_tilde, &glwe_ct->v,
		                               auto_key_collection);

		PvdaZnx* expected_b = pvda_znx_new(params_glwe->nn);
		for (int b = 0; b < bund; ++b)
		{
			memset(expected_b->ptr, 0, expected_b->nn * sizeof(*expected_b->ptr));
			expected_b->ptr[0] = m_univ->ptr[b];
			check_glwegadget(module, results[b], sk_prep, expected_b, max_err_length, critical_err_length);
		}
		pvda_znx_free(expected_b);
		for (int i = 0; i < bund; ++i) delete_glwegadget(results[i]);
		free(results);
	}

	for (uint64_t i = 0; i < k; ++i) delete_ggsw(ggsw_ksks[i]);
	free(ggsw_ksks);
	pvda_znx_free(m_univ);
	delete_automorphism_key_collection(auto_key_collection, 1);

	pvda_glwe_sk_free(sk);
	pvda_glwe_sk_prep_free(sk_prep);

	pvda_glwe_free(glwe_ct);

	DELETE_PVDA_PARAMS_GGSWGAD;
}

// =============================================
// |                                           |
// |     Error paths of prepared expansions    |
// |                                           |
// =============================================

// The prepared trace expansions free each unprepared element right after preparing it. If a later preparation
// fails, the cleanup block must not free the elements already deleted (double free).
// Failures are injected with fault_injection.h: pvdai_mat_coef_to_prep fails on its fail_at-th call.

#include "fault_injection.h"

static PvdaTstParams error_path_params = {
    .nn = 256, .k = 1, .kappa = 19, .nb_limbs = 15l * 2, .ciphertext_nb_limbs_tilde = 15l * 2, .sigma = 0};

#define ERROR_PATH_BUND 3

static GLWEAutomorphismKeyCollection* error_path_auto_keys(PvdaBackend* module, const PvdaGlweParams* params_glwe,
                                                           const GLWEGadgetParams* params_glwegadget,
                                                           const PvdaGlweSkPrep* sk_prep, const PvdaNoise* noise)
{
	GLWEAutomorphismKeyCollection* collection = new_automorphism_key_collection(2 * params_glwe->nn);
	for (uint64_t i = 1; (1ULL << i) <= params_glwe->nn; ++i)
	{
		int64_t p                     = (int64_t)params_glwe->nn / (1LL << (i - 1)) + 1;
		GLWEAutomorphismKey* auto_key = new_automorphism_key(module, params_glwegadget);
		PVDA_ASSERT(PVDA_EQ(i32, glwe_automorphism_key_generate(module, auto_key, sk_prep, p, noise), 0));
		glwegadget_key_collection_put_key(collection, auto_key, p);
	}
	return collection;
}

PVDA_TEST(glwegad_trace_expand_prepared, prepare_failure_no_double_free)
{
	PvdaTstParams* param = &error_path_params;
	INIT_PVDA_PARAMS_GGSWGAD(param);

	PvdaGlweSk* sk          = pvda_glwe_sk_new(params_glwe);
	PvdaGlweSkPrep* sk_prep = pvda_glwe_sk_prep_new(module, params_glwe);
	PvdaZnx* m_univ         = pvda_znx_new(params_glwe->nn);
	PvdaGlwe* glwe_ct       = pvda_glwe_new(module, params_glwe);

	pvda_glwe_sk_sample_uniform(pvda_test_rng(module), sk, 1);
	pvda_glwe_sk_prepare(module, sk_prep, sk);
	GLWEAutomorphismKeyCollection* auto_keys =
	    error_path_auto_keys(module, params_glwe, params_glwegadget, sk_prep, &noise);

	memset(m_univ->ptr, 0, m_univ->nn * sizeof(*m_univ->ptr));
	pvda_znx_sample_uniform_pow2(pvda_test_rng(module), m_univ, 1);
	glwegadget_packed_secret_encrypt(module, &glwe_ct->v, params_glwegadget, sk_prep, m_univ, ERROR_PATH_BUND, &noise);

	// results[0] must be pre-allocated (see the header), the others are allocated by the function
	GLWEGadgetCiphertextPrep* results[ERROR_PATH_BUND] = {0};
	results[0]                                         = new_glwegadget_prep(module, params_glwegadget);

	// Dry run: count the prepare calls, so the failure can target the second element of the preparation loop
	pvda_test_fault_mat_prep(module, 0);
	PVDA_ASSERT(PVDA_EQ(i32,
	                    packed_glwegadget_trace_expand_prepared(module, results, ERROR_PATH_BUND,
	                                                            params_glwegadget->l_tilde, &glwe_ct->v, auto_keys),
	                    0));
	int total_calls = pvda_test_fault_calls();
	PVDA_ASSERT(PVDA_GE(i32, total_calls, ERROR_PATH_BUND));

	pvda_test_fault_mat_prep(module, total_calls - ERROR_PATH_BUND + 2);
	PVDA_ASSERT(PVDA_EQ(i32,
	                    packed_glwegadget_trace_expand_prepared(module, results, ERROR_PATH_BUND,
	                                                            params_glwegadget->l_tilde, &glwe_ct->v, auto_keys),
	                    -1));

	pvda_test_fault_clear(module);

	for (int r = 0; r < ERROR_PATH_BUND; ++r) delete_glwegadget_prep(results[r]);
	delete_automorphism_key_collection(auto_keys, 1);
	pvda_glwe_sk_free(sk);
	pvda_glwe_sk_prep_free(sk_prep);
	pvda_znx_free(m_univ);
	pvda_glwe_free(glwe_ct);

	DELETE_PVDA_PARAMS_GGSWGAD;
}

PVDA_TEST(ggsw_trace_expand_prepared, prepare_failure_no_double_free)
{
	PvdaTstParams* param = &error_path_params;
	INIT_PVDA_PARAMS_GGSWGAD(param);

	uint64_t k  = params_glwe->k;
	uint64_t nn = params_glwe->nn;

	PvdaGlweSk* sk          = pvda_glwe_sk_new(params_glwe);
	PvdaGlweSkPrep* sk_prep = pvda_glwe_sk_prep_new(module, params_glwe);
	PvdaZnx* m_univ         = pvda_znx_new(params_glwe->nn);
	PvdaGlwe* glwe_ct       = pvda_glwe_new(module, params_glwe);

	pvda_glwe_sk_sample_uniform(pvda_test_rng(module), sk, 1);
	pvda_glwe_sk_prepare(module, sk_prep, sk);
	GLWEAutomorphismKeyCollection* auto_keys =
	    error_path_auto_keys(module, params_glwe, params_glwegadget, sk_prep, &noise);

	// GGSW encryptions of -sk_i, prepared
	GGSWCiphertextPrep** ggsw_ksks = calloc(k, sizeof(GGSWCiphertextPrep*));
	GGSWCiphertext* ggsw_tmp       = new_ggsw(params_ggsw);
	PvdaZnx* neg_sk_i              = pvda_znx_new(params_glwe->nn);
	for (uint64_t i = 0; i < k; ++i)
	{
		ggsw_ksks[i] = new_ggsw_prep(module, params_ggsw);
		for (uint64_t p = 0; p < nn; ++p) neg_sk_i->ptr[p] = -sk_prep->coefs[i * params_glwe->nn + p];
		PVDA_ASSERT(PVDA_EQ(i32, ggsw_secret_encrypt(module, ggsw_tmp, sk_prep, neg_sk_i, &noise), 0));
		PVDA_ASSERT(PVDA_EQ(i32, ggsw_prepare(module, ggsw_ksks[i], ggsw_tmp), 0));
	}
	pvda_znx_free(neg_sk_i);
	delete_ggsw(ggsw_tmp);

	memset(m_univ->ptr, 0, m_univ->nn * sizeof(*m_univ->ptr));
	pvda_znx_sample_uniform_pow2(pvda_test_rng(module), m_univ, 1);
	glwegadget_packed_secret_encrypt(module, &glwe_ct->v, params_glwegadget, sk_prep, m_univ, ERROR_PATH_BUND, &noise);

	GGSWCiphertextPrep* results[ERROR_PATH_BUND] = {0};

	// Dry run: count the prepare calls, so the failure can target the second element of the preparation loop
	pvda_test_fault_mat_prep(module, 0);
	PVDA_ASSERT(PVDA_EQ(i32,
	                    packed_glwegadget_trace_expand_ggsw_prepared(module, results, params_ggsw, ERROR_PATH_BUND,
	                                                                 params_glwegadget->l_tilde, &glwe_ct->v, auto_keys,
	                                                                 (const GGSWCiphertextPrep**)ggsw_ksks),
	                    0));
	int total_calls = pvda_test_fault_calls();
	PVDA_ASSERT(PVDA_GE(i32, total_calls, ERROR_PATH_BUND));

	pvda_test_fault_mat_prep(module, total_calls - ERROR_PATH_BUND + 2);
	PVDA_ASSERT(PVDA_EQ(i32,
	                    packed_glwegadget_trace_expand_ggsw_prepared(module, results, params_ggsw, ERROR_PATH_BUND,
	                                                                 params_glwegadget->l_tilde, &glwe_ct->v, auto_keys,
	                                                                 (const GGSWCiphertextPrep**)ggsw_ksks),
	                    -1));

	pvda_test_fault_clear(module);

	for (int r = 0; r < ERROR_PATH_BUND; ++r) delete_ggsw_prep(results[r]);
	for (uint64_t i = 0; i < k; ++i) delete_ggsw_prep(ggsw_ksks[i]);
	free(ggsw_ksks);
	delete_automorphism_key_collection(auto_keys, 1);
	pvda_glwe_sk_free(sk);
	pvda_glwe_sk_prep_free(sk_prep);
	pvda_znx_free(m_univ);
	pvda_glwe_free(glwe_ct);

	DELETE_PVDA_PARAMS_GGSWGAD;
}
