

#include <float.h>
#include <stdint.h>
#include <stdlib.h>
#include <string.h>

#include "adapter/backend_internal.h"
#include "common/error_internal.h"
#include "common/math_internal.h"
#include "ggsw_utils.h"
#include "pvda/ggsw/expand.h"
#include "pvda/ggsw/gadget.h"
#include "pvda/ggsw/ggsw.h"
#include "pvda/ggsw/key.h"
#include "pvda/ggsw/params.h"
#include "pvda/glwe/glwe.h"
#include "pvda/glwe/params.h"
#include "pvda/glwe/sk.h"
#include "pvda/poly/biv.h"
#include "pvda/poly/sample.h"
#include "pvda/poly/univ.h"
#include "pvda_test.h"
#include "test_utils.h"

/** @brief Automorphism keys of X -> X^(N/2^t + 1) for every 2^t < N. */
static PvdaAutokeySet* make_autokeys(PvdaBackend* module, const PvdaGlweParams* params_glwe,
                                     const PvdaGadgetParams* params_gadget, const PvdaGlweSkPrep* sk_prep,
                                     const PvdaNoise* noise)
{
	PvdaAutokeySet* set = pvda_autokey_set_new(2 * params_glwe->nn);
	PVDA_ASSERT(set != NULL);
	for (uint64_t i = 1; (1ULL << i) <= params_glwe->nn; ++i)
	{
		int64_t p        = (int64_t)params_glwe->nn / (1LL << (i - 1)) + 1;
		PvdaAutokey* key = pvda_autokey_new(module, params_gadget);
		PVDA_ASSERT(PVDA_EQ(int, pvda_autokey_keygen(module, pvda_test_rng(module), key, sk_prep, p, noise), 0));
		PVDA_ASSERT(pvda_autokey_set_add(set, key) == 0);
	}
	return set;
}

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

	int bundled[] = {1, 2, 4, 3, 5, 14, params_glwe->nn, params_glwe->nn - 1};

	PvdaAutokeySet* auto_key_collection = make_autokeys(module, params_glwe, params_gadget, sk_prep, &noise);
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

		PVDA_ASSERT(pvda_glwe_expand(module, views, (uint64_t)bund, &glwe_ct->v, auto_key_collection) == 0);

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

	pvda_autokey_set_free(auto_key_collection);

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

	int bundled[] = {1, 2, 4, 3, 5, 14, params_glwe->nn, params_glwe->nn - 1};

	PvdaAutokeySet* auto_key_collection = make_autokeys(module, params_glwe, params_gadget, sk_prep, &noise);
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
			PVDA_ASSERT(pvda_glwe_trace(module, &results[i]->v, &glwe_ct->v, (uint64_t)bund, (uint64_t)i,
			                            auto_key_collection) == 0);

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

	pvda_autokey_set_free(auto_key_collection);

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

	PvdaGlweSk* sk          = pvda_glwe_sk_new(params_glwe);
	PvdaGlweSkPrep* sk_prep = pvda_glwe_sk_prep_new(module, params_glwe);

	PvdaZnx* m_univ   = pvda_znx_new(params_glwe->nn);
	PvdaGlwe* glwe_ct = pvda_glwe_new(module, params_glwe);

	pvda_glwe_sk_sample_uniform(pvda_test_rng(module), sk, 1);
	pvda_glwe_sk_prepare(module, sk_prep, sk);

	int bundled[] = {2, 4, 3, 5, 14, 1};

	PvdaAutokeySet* auto_key_collection = make_autokeys(module, params_glwe, params_gadget, sk_prep, &noise);

	PvdaGgswKsk* ggsw_ksk = pvda_ggsw_ksk_new(module, params_ggsw);
	PVDA_ASSERT(pvda_ggsw_ksk_keygen(module, pvda_test_rng(module), ggsw_ksk, sk_prep, &noise) == 0);

	for (size_t bi = 0; bi < sizeof(bundled) / sizeof(bundled[0]); ++bi)
	{
		int bund = bundled[bi];

		memset(m_univ->ptr, 0, m_univ->nn * sizeof(*m_univ->ptr));

		// Get the message in univariate RnX form for expected result
		pvda_znx_sample_uniform_pow2(pvda_test_rng(module), m_univ, 1);

		PVDA_ASSERT(pvda_gadget_encrypt_packed(module, pvda_test_rng(module), &glwe_ct->v, params_gadget, sk_prep,
		                                       m_univ, (uint64_t)bund, &noise) == 0);

		PvdaGgsw** results = calloc(bund, sizeof(PvdaGgsw*));
		for (int i = 0; i < bund; ++i)
		{
			results[i] = pvda_ggsw_new(module, params_ggsw);
		}

		PVDA_ASSERT(pvda_ggsw_expand(module, results, (uint64_t)bund, &glwe_ct->v, auto_key_collection, ggsw_ksk) == 0);

		PvdaZnx* expected_b = pvda_znx_new(params_glwe->nn);
		for (int b = 0; b < bund; ++b)
		{
			memset(expected_b->ptr, 0, expected_b->nn * sizeof(*expected_b->ptr));
			expected_b->ptr[0] = m_univ->ptr[b];
			check_ggsw(module, results[b], sk_prep, expected_b, max_err_length, critical_err_length);
		}
		pvda_znx_free(expected_b);
		for (int i = 0; i < bund; ++i) pvda_ggsw_free(results[i]);
		free(results);
	}

	pvda_ggsw_ksk_free(ggsw_ksk);
	pvda_znx_free(m_univ);
	pvda_autokey_set_free(auto_key_collection);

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

	PvdaGlweSk* sk          = pvda_glwe_sk_new(params_glwe);
	PvdaGlweSkPrep* sk_prep = pvda_glwe_sk_prep_new(module, params_glwe);

	PvdaZnx* m_univ   = pvda_znx_new(params_glwe->nn);
	PvdaGlwe* glwe_ct = pvda_glwe_new(module, params_glwe);

	pvda_glwe_sk_sample_uniform(pvda_test_rng(module), sk, 1);
	pvda_glwe_sk_prepare(module, sk_prep, sk);

	int bundled[] = {2, 4, 3, 5, 14, 1};

	PvdaAutokeySet* auto_key_collection = make_autokeys(module, params_glwe, params_gadget, sk_prep, &noise);

	for (size_t bi = 0; bi < sizeof(bundled) / sizeof(bundled[0]); ++bi)
	{
		int bund = bundled[bi];

		memset(m_univ->ptr, 0, m_univ->nn * sizeof(*m_univ->ptr));

		// Get the message in univariate RnX form for expected result
		pvda_znx_sample_uniform_pow2(pvda_test_rng(module), m_univ, 1);

		PVDA_ASSERT(pvda_gadget_encrypt_packed(module, pvda_test_rng(module), &glwe_ct->v, params_gadget, sk_prep,
		                                       m_univ, (uint64_t)bund, &noise) == 0);

		PvdaGadget** results = calloc(bund, sizeof(PvdaGadget*));
		for (int i = 0; i < bund; ++i)
		{
			results[i] = pvda_gadget_new(module, params_gadget);
		}

		PVDA_ASSERT(pvda_gadget_expand(module, results, (uint64_t)bund, &glwe_ct->v, auto_key_collection) == 0);

		PvdaZnx* expected_b = pvda_znx_new(params_glwe->nn);
		for (int b = 0; b < bund; ++b)
		{
			memset(expected_b->ptr, 0, expected_b->nn * sizeof(*expected_b->ptr));
			expected_b->ptr[0] = m_univ->ptr[b];
			check_gadget(module, results[b], sk_prep, expected_b, max_err_length, critical_err_length);
		}
		pvda_znx_free(expected_b);
		for (int i = 0; i < bund; ++i) pvda_gadget_free(results[i]);
		free(results);
	}

	pvda_znx_free(m_univ);
	pvda_autokey_set_free(auto_key_collection);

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

// A failure while preparing is returned and leaves nothing allocated: the leak checker of the sanitizer builds checks
// the second part. Failures are injected with fault_injection.h: pvdai_mat_coef_to_prep fails on its fail_at-th call.

#include "fault_injection.h"

static PvdaTstParams error_path_params = {
    .nn = 256, .k = 1, .kappa = 19, .nb_limbs = 15l * 2, .ciphertext_nb_limbs_tilde = 15l * 2, .sigma = 0};

#define ERROR_PATH_BUND 3

PVDA_TEST(gadget_prep_expand, prepare_failure_is_returned)
{
	PvdaTstParams* param = &error_path_params;
	INIT_PVDA_PARAMS_GGSWGAD(param);

	PvdaGlweSk* sk          = pvda_glwe_sk_new(params_glwe);
	PvdaGlweSkPrep* sk_prep = pvda_glwe_sk_prep_new(module, params_glwe);
	PvdaZnx* m_univ         = pvda_znx_new(params_glwe->nn);
	PvdaGlwe* glwe_ct       = pvda_glwe_new(module, params_glwe);

	pvda_glwe_sk_sample_uniform(pvda_test_rng(module), sk, 1);
	pvda_glwe_sk_prepare(module, sk_prep, sk);
	PvdaAutokeySet* auto_keys = make_autokeys(module, params_glwe, params_gadget, sk_prep, &noise);

	memset(m_univ->ptr, 0, m_univ->nn * sizeof(*m_univ->ptr));
	pvda_znx_sample_uniform_pow2(pvda_test_rng(module), m_univ, 1);
	PVDA_ASSERT(pvda_gadget_encrypt_packed(module, pvda_test_rng(module), &glwe_ct->v, params_gadget, sk_prep, m_univ,
	                                       ERROR_PATH_BUND, &noise) == 0);

	PvdaGadgetParams all_params;
	PVDA_ASSERT(pvda_gadget_params_init(&all_params, params_glwe, params_gadget->log2_base,
	                                    ERROR_PATH_BUND * params_gadget->nb_limbs) == 0);
	PvdaGadgetPrep* res = pvda_gadget_prep_new(module, &all_params);

	pvda_test_fault_mat_prep(module, 0);
	PVDA_ASSERT(PVDA_EQ(int, pvda_gadget_prep_expand(module, res, ERROR_PATH_BUND, &glwe_ct->v, auto_keys), 0));
	int total_calls = pvda_test_fault_calls();
	PVDA_ASSERT(PVDA_GE(int, total_calls, 1));

	pvda_test_fault_mat_prep(module, total_calls);
	PVDA_ASSERT(PVDA_NE(int, pvda_gadget_prep_expand(module, res, ERROR_PATH_BUND, &glwe_ct->v, auto_keys), 0));
	pvda_test_fault_clear(module);

	pvda_gadget_prep_free(res);
	pvda_autokey_set_free(auto_keys);
	pvda_glwe_sk_free(sk);
	pvda_glwe_sk_prep_free(sk_prep);
	pvda_znx_free(m_univ);
	pvda_glwe_free(glwe_ct);

	DELETE_PVDA_PARAMS_GGSWGAD;
}

PVDA_TEST(ggsw_prep_expand, prepare_failure_is_returned)
{
	PvdaTstParams* param = &error_path_params;
	INIT_PVDA_PARAMS_GGSWGAD(param);

	PvdaGlweSk* sk          = pvda_glwe_sk_new(params_glwe);
	PvdaGlweSkPrep* sk_prep = pvda_glwe_sk_prep_new(module, params_glwe);
	PvdaZnx* m_univ         = pvda_znx_new(params_glwe->nn);
	PvdaGlwe* glwe_ct       = pvda_glwe_new(module, params_glwe);

	pvda_glwe_sk_sample_uniform(pvda_test_rng(module), sk, 1);
	pvda_glwe_sk_prepare(module, sk_prep, sk);
	PvdaAutokeySet* auto_keys = make_autokeys(module, params_glwe, params_gadget, sk_prep, &noise);
	PvdaGgswKsk* ggsw_ksk     = pvda_ggsw_ksk_new(module, params_ggsw);
	PVDA_ASSERT(pvda_ggsw_ksk_keygen(module, pvda_test_rng(module), ggsw_ksk, sk_prep, &noise) == 0);

	memset(m_univ->ptr, 0, m_univ->nn * sizeof(*m_univ->ptr));
	pvda_znx_sample_uniform_pow2(pvda_test_rng(module), m_univ, 1);
	PVDA_ASSERT(pvda_gadget_encrypt_packed(module, pvda_test_rng(module), &glwe_ct->v, params_gadget, sk_prep, m_univ,
	                                       ERROR_PATH_BUND, &noise) == 0);

	PvdaGgswPrep* results[ERROR_PATH_BUND] = {0};
	for (int r = 0; r < ERROR_PATH_BUND; ++r) results[r] = pvda_ggsw_prep_new(module, params_ggsw);

	// Dry run: count the prepare calls, then fail the second preparation of the outputs
	pvda_test_fault_mat_prep(module, 0);
	PVDA_ASSERT(
	    PVDA_EQ(int, pvda_ggsw_prep_expand(module, results, ERROR_PATH_BUND, &glwe_ct->v, auto_keys, ggsw_ksk), 0));
	int total_calls = pvda_test_fault_calls();
	PVDA_ASSERT(PVDA_GE(int, total_calls, ERROR_PATH_BUND));

	pvda_test_fault_mat_prep(module, total_calls - ERROR_PATH_BUND + 2);
	PVDA_ASSERT(
	    PVDA_NE(int, pvda_ggsw_prep_expand(module, results, ERROR_PATH_BUND, &glwe_ct->v, auto_keys, ggsw_ksk), 0));
	pvda_test_fault_clear(module);

	for (int r = 0; r < ERROR_PATH_BUND; ++r) pvda_ggsw_prep_free(results[r]);
	pvda_ggsw_ksk_free(ggsw_ksk);
	pvda_autokey_set_free(auto_keys);
	pvda_glwe_sk_free(sk);
	pvda_glwe_sk_prep_free(sk_prep);
	pvda_znx_free(m_univ);
	pvda_glwe_free(glwe_ct);

	DELETE_PVDA_PARAMS_GGSWGAD;
}
