
#include <float.h>
#include <stdint.h>
#include <string.h>

#include "adapter/backend_internal.h"
#include "hebits.h"
#include "pvda/ggsw/ggsw.h"
#include "pvda/ggsw/params.h"
#include "pvda/glwe/glwe.h"
#include "pvda/glwe/params.h"
#include "pvda/glwe/sk.h"
#include "pvda/poly/biv.h"
#include "pvda/poly/sample.h"
#include "pvda/poly/univ.h"
#include "pvda_test.h"
#include "test_utils.h"

/** The test is done without error, it is a proof of concept*/
PVDA_TEST_P(hebits_cmux_unprepared, without_error, PvdaTstParams, default_params_fn)
{
	INIT_PVDA_PARAMS_GGSW(param);

	//! Variance of the error's normal distributions
	noise.sigma = 0;

	PvdaGlweSk* sk_ggsw          = pvda_glwe_sk_new(params_glwe);
	PvdaGlweSkPrep* sk_glwe_prep = pvda_glwe_sk_prep_new(module, params_glwe);

	PvdaGgsw* ggsw = pvda_ggsw_new(module, params_ggsw);

	PvdaTnx* m1 = pvda_tnx_new(params_glwe->nn);
	PvdaTnx* m2 = pvda_tnx_new(params_glwe->nn);

	PvdaGlwe* glwe1 = pvda_glwe_new(module, params_glwe);
	PvdaGlwe* glwe2 = pvda_glwe_new(module, params_glwe);
	PvdaGlwe* res   = pvda_glwe_new(module, params_glwe);

	PvdaBiv* res_biv = pvda_biv_new(module, params_glwe->nb_limbs_mask, params_glwe->log2_base);
	PvdaTnx* res_tnx = pvda_tnx_new(params_glwe->nn);

	PvdaZnx* m_sel = pvda_znx_new(params_glwe->nn);

	pvda_glwe_sk_sample_uniform(pvda_test_rng(module), sk_ggsw, 3);
	pvda_glwe_sk_prepare(module, sk_glwe_prep, sk_ggsw);

	pvda_znx_sample_uniform_pow2(pvda_test_rng(module), &(PvdaZnx){.nn = m1->nn, .ptr = (int64_t*)m1->ptr}, 62);
	pvda_znx_sample_uniform_pow2(pvda_test_rng(module), &(PvdaZnx){.nn = m2->nn, .ptr = (int64_t*)m2->ptr}, 62);

	pvda_test_glwe_encrypt_tnx(module, &glwe1->v, sk_glwe_prep, m1, &noise);
	pvda_test_glwe_encrypt_tnx(module, &glwe2->v, sk_glwe_prep, m2, &noise);

	//Case 0:
	memset(m_sel->ptr, 0, m_sel->nn * sizeof(*m_sel->ptr));
	PVDA_ASSERT(pvda_ggsw_encrypt(module, pvda_test_rng(module), ggsw, sk_glwe_prep, m_sel, &noise) == 0);

	hebits_cmux_unprepared(module, &res->v, &glwe1->v, &glwe2->v, ggsw, 1);

	pvda_glwe_decrypt(module, &res_biv->v, sk_glwe_prep, &res->v);

	pvda_biv_to_tnx(module, res_tnx, &res_biv->v, 0);

	int decomp_noise_bits = 15;  //TODO: put a real threshold
	assert_tnx_close_enough_vec(res_tnx->ptr, m1->ptr, params_glwe->nn, decomp_noise_bits);

	//Case 1:
	//
	//
	m_sel->ptr[0] = 1;
	PVDA_ASSERT(pvda_ggsw_encrypt(module, pvda_test_rng(module), ggsw, sk_glwe_prep, m_sel, &noise) == 0);

	hebits_cmux_unprepared(module, &res->v, &glwe1->v, &glwe2->v, ggsw, 1);

	pvda_glwe_decrypt(module, &res_biv->v, sk_glwe_prep, &res->v);

	pvda_biv_to_tnx(module, res_tnx, &res_biv->v, 0);

	assert_tnx_close_enough_vec(res_tnx->ptr, m2->ptr, params_glwe->nn, decomp_noise_bits);

	pvda_tnx_free(m1);
	pvda_tnx_free(m2);

	pvda_glwe_free(glwe1);
	pvda_glwe_free(glwe2);
	pvda_glwe_free(res);

	pvda_ggsw_free(ggsw);

	pvda_biv_free(res_biv);
	pvda_tnx_free(res_tnx);
	pvda_znx_free(m_sel);

	pvda_glwe_sk_free(sk_ggsw);
	pvda_glwe_sk_prep_free(sk_glwe_prep);

	DELETE_PVDA_PARAMS_GGSW;
}

PVDA_TEST_P(hebits_cmux_prepared, without_error, PvdaTstParams, default_params_fn)
{
	INIT_PVDA_PARAMS_GGSW(param);

	//! Variance of the error's normal distributions
	noise.sigma = 0;

	PvdaGlweSk* sk_ggsw          = pvda_glwe_sk_new(params_glwe);
	PvdaGlweSkPrep* sk_glwe_prep = pvda_glwe_sk_prep_new(module, params_glwe);

	PvdaGgsw* ggsw          = pvda_ggsw_new(module, params_ggsw);
	PvdaGgswPrep* ggsw_prep = pvda_ggsw_prep_new(module, params_ggsw);

	PvdaTnx* m1 = pvda_tnx_new(params_glwe->nn);
	PvdaTnx* m2 = pvda_tnx_new(params_glwe->nn);

	PvdaGlwe* glwe1 = pvda_glwe_new(module, params_glwe);
	PvdaGlwe* glwe2 = pvda_glwe_new(module, params_glwe);
	PvdaGlwe* res   = pvda_glwe_new(module, params_glwe);

	PvdaBiv* res_biv = pvda_biv_new(module, params_glwe->nb_limbs_mask, params_glwe->log2_base);
	PvdaTnx* res_tnx = pvda_tnx_new(params_glwe->nn);

	PvdaZnx* m_sel = pvda_znx_new(params_glwe->nn);

	//Generate a secret key
	pvda_glwe_sk_sample_uniform(pvda_test_rng(module), sk_ggsw, 3);
	pvda_glwe_sk_prepare(module, sk_glwe_prep, sk_ggsw);

	// Generate random inputs for the Mux gate
	pvda_znx_sample_uniform_pow2(pvda_test_rng(module), &(PvdaZnx){.nn = m1->nn, .ptr = (int64_t*)m1->ptr}, 62);
	pvda_znx_sample_uniform_pow2(pvda_test_rng(module), &(PvdaZnx){.nn = m2->nn, .ptr = (int64_t*)m2->ptr}, 62);

	// Encrypt (to GLWE) the inputs
	pvda_test_glwe_encrypt_tnx(module, &glwe1->v, sk_glwe_prep, m1, &noise);
	pvda_test_glwe_encrypt_tnx(module, &glwe2->v, sk_glwe_prep, m2, &noise);

	//Case 0:
	memset(m_sel->ptr, 0, m_sel->nn * sizeof(*m_sel->ptr));
	// Encrypt a 0 into ggsw to have a selection signal of 0
	PVDA_ASSERT(pvda_ggsw_encrypt(module, pvda_test_rng(module), ggsw, sk_glwe_prep, m_sel, &noise) == 0);
	// Prepare the ggsw
	PVDA_ASSERT(pvda_ggsw_prepare(module, ggsw_prep, ggsw) == 0);
	// And use it as the selector in a Mux gate.
	// The output should be a ciphertext of m1
	hebits_cmux(module, &res->v, &glwe1->v, &glwe2->v, ggsw_prep, 1);

	// Check that indeed res is an encryption of m1 with at least the decomp_noise_bits MSB
	// equal to m1
	pvda_glwe_decrypt(module, &res_biv->v, sk_glwe_prep, &res->v);
	pvda_biv_to_tnx(module, res_tnx, &res_biv->v, 0);
	int decomp_noise_bits = 15;  //TODO: put a real threshold
	assert_tnx_close_enough_vec(res_tnx->ptr, m1->ptr, params_glwe->nn, decomp_noise_bits);

	//Case 1:
	//

	// Encrypt a 1 into ggsw to have a selection signal of 2
	m_sel->ptr[0] = 1;
	PVDA_ASSERT(pvda_ggsw_encrypt(module, pvda_test_rng(module), ggsw, sk_glwe_prep, m_sel, &noise) == 0);
	// Prepare the ggsw
	PVDA_ASSERT(pvda_ggsw_prepare(module, ggsw_prep, ggsw) == 0);

	// And use it as the selector in a Mux gate.
	// The output should now be a ciphertext of m2 due to the selection signal being 1
	hebits_cmux(module, &res->v, &glwe1->v, &glwe2->v, ggsw_prep, 1);

	// Check that indeed res is an encryption of m1 with at least the decomp_noise_bits MSB
	// equal to m2
	pvda_glwe_decrypt(module, &res_biv->v, sk_glwe_prep, &res->v);
	pvda_biv_to_tnx(module, res_tnx, &res_biv->v, 0);
	assert_tnx_close_enough_vec(res_tnx->ptr, m2->ptr, params_glwe->nn, decomp_noise_bits);

	pvda_tnx_free(m1);
	pvda_tnx_free(m2);

	pvda_glwe_free(glwe1);
	pvda_glwe_free(glwe2);
	pvda_glwe_free(res);

	pvda_ggsw_free(ggsw);
	pvda_ggsw_prep_free(ggsw_prep);

	pvda_biv_free(res_biv);
	pvda_tnx_free(res_tnx);
	pvda_znx_free(m_sel);

	pvda_glwe_sk_free(sk_ggsw);
	pvda_glwe_sk_prep_free(sk_glwe_prep);

	DELETE_PVDA_PARAMS_GGSW;
}

/**
 * Tests that the HEBits CMux gate works as intended (select an input using an
 * encrypted selection signal)
 */
PVDA_TEST_P(hebits_cmux_prepared, with_error, PvdaTstParams, default_params_fn)
{
	INIT_PVDA_PARAMS_GGSW(param);

	PvdaGlweSk* sk_ggsw          = pvda_glwe_sk_new(params_glwe);
	PvdaGlweSkPrep* sk_glwe_prep = pvda_glwe_sk_prep_new(module, params_glwe);

	PvdaGgsw* ggsw          = pvda_ggsw_new(module, params_ggsw);
	PvdaGgswPrep* ggsw_prep = pvda_ggsw_prep_new(module, params_ggsw);

	PvdaTnx* m1 = pvda_tnx_new(params_glwe->nn);
	PvdaTnx* m2 = pvda_tnx_new(params_glwe->nn);

	PvdaGlwe* glwe1 = pvda_glwe_new(module, params_glwe);
	PvdaGlwe* glwe2 = pvda_glwe_new(module, params_glwe);
	PvdaGlwe* res   = pvda_glwe_new(module, params_glwe);

	PvdaBiv* res_biv = pvda_biv_new(module, params_glwe->nb_limbs_mask, params_glwe->log2_base);
	PvdaTnx* res_tnx = pvda_tnx_new(params_glwe->nn);

	PvdaZnx* m_sel = pvda_znx_new(params_glwe->nn);

	//Generate a secret key
	pvda_glwe_sk_sample_uniform(pvda_test_rng(module), sk_ggsw, 3);
	pvda_glwe_sk_prepare(module, sk_glwe_prep, sk_ggsw);

	// Generate random inputs for the Mux gate
	pvda_znx_sample_uniform_pow2(pvda_test_rng(module), &(PvdaZnx){.nn = m1->nn, .ptr = (int64_t*)m1->ptr}, 62);
	pvda_znx_sample_uniform_pow2(pvda_test_rng(module), &(PvdaZnx){.nn = m2->nn, .ptr = (int64_t*)m2->ptr}, 62);

	// Encrypt (to GLWE) the inputs
	pvda_test_glwe_encrypt_tnx(module, &glwe1->v, sk_glwe_prep, m1, &noise);
	pvda_test_glwe_encrypt_tnx(module, &glwe2->v, sk_glwe_prep, m2, &noise);

	//Case 0:
	memset(m_sel->ptr, 0, m_sel->nn * sizeof(*m_sel->ptr));
	// Encrypt a 0 into ggsw to have a selection signal of 0
	PVDA_ASSERT(pvda_ggsw_encrypt(module, pvda_test_rng(module), ggsw, sk_glwe_prep, m_sel, &noise) == 0);
	// Prepare the ggsw
	PVDA_ASSERT(pvda_ggsw_prepare(module, ggsw_prep, ggsw) == 0);
	// And use it as the selector in a Mux gate.
	// The output should be a ciphertext of m1
	hebits_cmux(module, &res->v, &glwe1->v, &glwe2->v, ggsw_prep, 1);

	// Check that indeed res is an encryption of m1 with at least the decomp_noise_bits MSB
	// equal to m1
	pvda_glwe_decrypt(module, &res_biv->v, sk_glwe_prep, &res->v);
	pvda_biv_to_tnx(module, res_tnx, &res_biv->v, 0);
	int decomp_noise_bits = 5;  //TODO: put a real threshold
	assert_tnx_close_enough_vec(res_tnx->ptr, m1->ptr, params_glwe->nn, decomp_noise_bits);

	//Case 1:
	//

	// Encrypt a 1 into ggsw to have a selection signal of 2
	m_sel->ptr[0] = 1;
	PVDA_ASSERT(pvda_ggsw_encrypt(module, pvda_test_rng(module), ggsw, sk_glwe_prep, m_sel, &noise) == 0);
	// Prepare the ggsw
	PVDA_ASSERT(pvda_ggsw_prepare(module, ggsw_prep, ggsw) == 0);

	// And use it as the selector in a Mux gate.
	// The output should now be a ciphertext of m2 due to the selection signal being 1
	hebits_cmux(module, &res->v, &glwe1->v, &glwe2->v, ggsw_prep, 1);

	// Check that indeed res is an encryption of m1 with at least the decomp_noise_bits MSB
	// equal to m2
	pvda_glwe_decrypt(module, &res_biv->v, sk_glwe_prep, &res->v);
	pvda_biv_to_tnx(module, res_tnx, &res_biv->v, 0);
	assert_tnx_close_enough_vec(res_tnx->ptr, m2->ptr, params_glwe->nn, decomp_noise_bits);

	pvda_tnx_free(m1);
	pvda_tnx_free(m2);

	pvda_glwe_free(glwe1);
	pvda_glwe_free(glwe2);
	pvda_glwe_free(res);

	pvda_ggsw_free(ggsw);
	pvda_ggsw_prep_free(ggsw_prep);

	pvda_biv_free(res_biv);
	pvda_tnx_free(res_tnx);
	pvda_znx_free(m_sel);

	pvda_glwe_sk_free(sk_ggsw);
	pvda_glwe_sk_prep_free(sk_glwe_prep);

	DELETE_PVDA_PARAMS_GGSW;
}

PVDA_TEST_P(hebits_cmux_tree, normal, PvdaTstParams, default_params_fn)
{
	INIT_PVDA_PARAMS_GGSW(param);

	PvdaGlweSk* sk_ggsw          = pvda_glwe_sk_new(params_glwe);
	PvdaGlweSkPrep* sk_glwe_prep = pvda_glwe_sk_prep_new(module, params_glwe);

	PvdaGgsw* ggsw           = pvda_ggsw_new(module, params_ggsw);
	PvdaGgswPrep* ggsw_prep0 = pvda_ggsw_prep_new(module, params_ggsw);
	PvdaGgswPrep* ggsw_prep1 = pvda_ggsw_prep_new(module, params_ggsw);

	// How many inputs to put in the tree, and its log2
	enum { num_msgs = 64, msgs_log2 = 6 };
	// Different values of selection that we will try
	int selections[] = {0, 1, 2, 3, 5, 7, 8, 13, 17, 31, 32, 33, 34};

	// The original unencrypted inputs
	PvdaTnx* ms[num_msgs];

	PvdaGlwe* glwes[num_msgs];
	PvdaGlwe* res = pvda_glwe_new(module, params_glwe);

	PvdaBiv* res_biv = pvda_biv_new(module, params_glwe->nb_limbs_mask, params_glwe->log2_base);
	PvdaTnx* res_tnx = pvda_tnx_new(params_glwe->nn);

	PvdaZnx* m_sel = pvda_znx_new(params_glwe->nn);

	pvda_glwe_sk_sample_uniform(pvda_test_rng(module), sk_ggsw, 2);
	pvda_glwe_sk_prepare(module, sk_glwe_prep, sk_ggsw);

	//Generate the inputs, in plaintext at ms and encrypted at glwes
	for (int i = 0; i < num_msgs; ++i)
	{
		ms[i]    = pvda_tnx_new(params_glwe->nn);
		glwes[i] = pvda_glwe_new(module, params_glwe);
		pvda_znx_sample_uniform_pow2(pvda_test_rng(module), &(PvdaZnx){.nn = ms[i]->nn, .ptr = (int64_t*)ms[i]->ptr},
		                             64);
		pvda_test_glwe_encrypt_tnx(module, &glwes[i]->v, sk_glwe_prep, ms[i], &noise);
	}

	// Prepare a GGSW for 0 and another for 1
	memset(m_sel->ptr, 0, m_sel->nn * sizeof(*m_sel->ptr));
	PVDA_ASSERT(pvda_ggsw_encrypt(module, pvda_test_rng(module), ggsw, sk_glwe_prep, m_sel, &noise) == 0);

	PVDA_ASSERT(pvda_ggsw_prepare(module, ggsw_prep0, ggsw) == 0);

	m_sel->ptr[0] = 1;
	PVDA_ASSERT(pvda_ggsw_encrypt(module, pvda_test_rng(module), ggsw, sk_glwe_prep, m_sel, &noise) == 0);

	PVDA_ASSERT(pvda_ggsw_prepare(module, ggsw_prep1, ggsw) == 0);

	PvdaGgswPrep* selector[msgs_log2];
	for (size_t i = 0; i < sizeof(selections) / sizeof(selections[0]); ++i)
	{
		int sel = selections[i];
		// Create a selector set using the GGSW for 0 and 1 that corresponds to value sel
		// Classic binary digit decomposition algorithm, but we choose which GGSW to
		// use
		for (int j = 0; j < msgs_log2; ++j)
		{
			uint64_t v = sel % 2;
			if (v)
			{
				selector[j] = ggsw_prep1;
			}
			else
			{
				selector[j] = ggsw_prep0;
			}
			sel >>= 1;
		}

		// Do not forget to restore sel to the actual value since we destroyed it while decomposing it
		sel = selections[i];

		hebits_cmux_tree(module, &res->v, (PvdaGlwe**)glwes, num_msgs, (const PvdaGgswPrep**)selector, msgs_log2, 0);
		pvda_glwe_normalize(module, &res->v, &res->v);

		pvda_glwe_decrypt(module, &res_biv->v, sk_glwe_prep, &res->v);
		pvda_biv_to_tnx(module, res_tnx, &res_biv->v, 0);

		int decomp_noise_bits = 10;
		assert_tnx_close_enough_vec(res_tnx->ptr, ms[sel]->ptr, params_glwe->nn, decomp_noise_bits);
	}

	for (int i = 0; i < num_msgs; ++i)
	{
		pvda_tnx_free(ms[i]);
		pvda_glwe_free(glwes[i]);
	}
	pvda_glwe_free(res);

	pvda_ggsw_free(ggsw);
	pvda_ggsw_prep_free(ggsw_prep0);
	pvda_ggsw_prep_free(ggsw_prep1);

	pvda_biv_free(res_biv);
	pvda_tnx_free(res_tnx);
	pvda_znx_free(m_sel);

	pvda_glwe_sk_free(sk_ggsw);
	pvda_glwe_sk_prep_free(sk_glwe_prep);

	DELETE_PVDA_PARAMS_GGSW;
}
