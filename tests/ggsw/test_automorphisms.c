
#include <float.h>
#include <stdint.h>

#include "adapter/backend_internal.h"
#include "ggsw_utils.h"
#include "pvda/common/status.h"
#include "pvda/ggsw/expand.h"
#include "pvda/ggsw/key.h"
#include "pvda/glwe/glwe.h"
#include "pvda/glwe/params.h"
#include "pvda/glwe/sk.h"
#include "pvda/poly/biv.h"
#include "pvda/poly/sample.h"
#include "pvda/poly/univ.h"
#include "pvda_test.h"
#include "test_utils.h"

PVDA_TEST_P(automorphism, generate_key, PvdaTstParams, default_params_fn)
{
	INIT_PVDA_PARAMS_GGSWGAD(param);

	PvdaGlweSk* sk                = pvda_glwe_sk_new(params_glwe);
	PvdaGlweSkPrep* sk_prep       = pvda_glwe_sk_prep_new(module, params_glwe);
	PvdaAutokey* automorphism_key = pvda_autokey_new(module, params_gadget);

	pvda_glwe_sk_sample_uniform(pvda_test_rng(module), sk, 3);
	pvda_glwe_sk_prepare(module, sk_prep, sk);

	int c = pvda_autokey_keygen(module, pvda_test_rng(module), automorphism_key, sk_prep, 7, &noise);

	PVDA_ASSERT(c == 0);
	PVDA_ASSERT(PVDA_EQ(i64, automorphism_key->p, 7));
	PVDA_ASSERT(PVDA_EQ(int, pvda_autokey_keygen(module, pvda_test_rng(module), automorphism_key, sk_prep, 8, &noise),
	                    PVDA_STATUS_INVALID_ARGUMENT));
	pvda_glwe_sk_free(sk);
	pvda_glwe_sk_prep_free(sk_prep);
	pvda_autokey_free(automorphism_key);
	DELETE_PVDA_PARAMS_GGSWGAD;
}

PVDA_TEST_P(automorphism, no_noise, PvdaTstParams, default_params_fn)
{
	INIT_PVDA_PARAMS_GGSWGAD(param);

	noise.sigma = 0;

	PvdaGlweSk* sk                = pvda_glwe_sk_new(params_glwe);
	PvdaGlweSkPrep* sk_prep       = pvda_glwe_sk_prep_new(module, params_glwe);
	PvdaAutokey* automorphism_key = pvda_autokey_new(module, params_gadget);

	PvdaTnx* m_univ_tnx     = pvda_tnx_new(params_glwe->nn);
	PvdaTnx* m_expected_tnx = pvda_tnx_new(params_glwe->nn);
	PvdaTnx* m_observed_tnx = pvda_tnx_new(params_glwe->nn);
	PvdaBiv* m_auto         = pvda_biv_new(module, params_glwe->nb_limbs_mask, params_glwe->log2_base);
	PvdaGlwe* glwe_ct       = pvda_glwe_new(module, params_glwe);
	PvdaGlwe* glwe_res      = pvda_glwe_new(module, params_glwe);
	PvdaGlwe* glwe_norm     = pvda_glwe_new(module, params_glwe);

	pvda_glwe_sk_sample_uniform(pvda_test_rng(module), sk, 1);
	pvda_glwe_sk_prepare(module, sk_prep, sk);

	pvda_znx_sample_uniform_pow2(pvda_test_rng(module),
	                             &(PvdaZnx){.nn = m_univ_tnx->nn, .ptr = (int64_t*)m_univ_tnx->ptr}, 64);
	pvda_test_glwe_encrypt_tnx(module, &glwe_ct->v, sk_prep, m_univ_tnx, &noise);

	int auto_ps[] = {1, 3, 5, 7, 9, 13, 21, 29, 45, 91, -1, -3};

	for (size_t i = 0; i < sizeof(auto_ps) / sizeof(auto_ps[0]); ++i)
	{
		int auto_p = auto_ps[i];
		PVDA_ASSERT(pvda_autokey_keygen(module, pvda_test_rng(module), automorphism_key, sk_prep, auto_p, &noise) == 0);

		PVDA_ASSERT(pvda_glwe_automorphism(module, &glwe_res->v, &glwe_ct->v, automorphism_key) == 0);
		pvda_glwe_normalize(module, &glwe_norm->v, &glwe_res->v);

		pvda_glwe_decrypt(module, &m_auto->v, sk_prep, &glwe_norm->v);
		pvda_biv_to_tnx(module, m_observed_tnx, &m_auto->v, 0);

		pvdai_znx_automorphism(module, &(PvdaZnx){.nn = m_expected_tnx->nn, .ptr = (int64_t*)m_expected_tnx->ptr},
		                       &(PvdaZnx){.nn = m_univ_tnx->nn, .ptr = (int64_t*)m_univ_tnx->ptr}, auto_p);

		int64_t decomp_noise_bits = info_bits_half_prod(params_glwe, params_gadget);

		for (uint64_t p = 0; p < params_glwe->nn; ++p)
			assert_tnx_close_enough(m_observed_tnx->ptr[p], m_expected_tnx->ptr[p], decomp_noise_bits);
	}

	pvda_glwe_sk_free(sk);
	pvda_glwe_sk_prep_free(sk_prep);
	pvda_autokey_free(automorphism_key);

	pvda_tnx_free(m_univ_tnx);
	pvda_tnx_free(m_observed_tnx);
	pvda_tnx_free(m_expected_tnx);
	pvda_glwe_free(glwe_ct);
	pvda_glwe_free(glwe_norm);
	pvda_glwe_free(glwe_res);

	pvda_biv_free(m_auto);

	DELETE_PVDA_PARAMS_GGSWGAD;
}

PVDA_TEST_P(automorphism, noise, PvdaTstParams, default_params_fn)
{
	INIT_PVDA_PARAMS_GGSWGAD(param);

	PvdaGlweSk* sk                = pvda_glwe_sk_new(params_glwe);
	PvdaGlweSkPrep* sk_prep       = pvda_glwe_sk_prep_new(module, params_glwe);
	PvdaAutokey* automorphism_key = pvda_autokey_new(module, params_gadget);

	PvdaTnx* m_univ_tnx     = pvda_tnx_new(params_glwe->nn);
	PvdaTnx* m_expected_tnx = pvda_tnx_new(params_glwe->nn);
	PvdaTnx* m_observed_tnx = pvda_tnx_new(params_glwe->nn);
	PvdaBiv* m_auto         = pvda_biv_new(module, params_glwe->nb_limbs_mask, params_glwe->log2_base);
	PvdaGlwe* glwe_ct       = pvda_glwe_new(module, params_glwe);
	PvdaGlwe* glwe_res      = pvda_glwe_new(module, params_glwe);
	PvdaGlwe* glwe_norm     = pvda_glwe_new(module, params_glwe);

	pvda_glwe_sk_sample_uniform(pvda_test_rng(module), sk, 1);
	pvda_glwe_sk_prepare(module, sk_prep, sk);

	pvda_znx_sample_uniform_pow2(pvda_test_rng(module),
	                             &(PvdaZnx){.nn = m_univ_tnx->nn, .ptr = (int64_t*)m_univ_tnx->ptr}, 64);
	pvda_test_glwe_encrypt_tnx(module, &glwe_ct->v, sk_prep, m_univ_tnx, &noise);

	int auto_ps[] = {1, 3, 5, 7, 9, 13, 21, 29, 45, 91, -1, -3};

	for (size_t i = 0; i < sizeof(auto_ps) / sizeof(auto_ps[0]); ++i)
	{
		int auto_p = auto_ps[i];
		PVDA_ASSERT(pvda_autokey_keygen(module, pvda_test_rng(module), automorphism_key, sk_prep, auto_p, &noise) == 0);

		PVDA_ASSERT(pvda_glwe_automorphism(module, &glwe_res->v, &glwe_ct->v, automorphism_key) == 0);
		pvda_glwe_normalize(module, &glwe_norm->v, &glwe_res->v);

		pvda_glwe_decrypt(module, &m_auto->v, sk_prep, &glwe_norm->v);
		pvda_biv_to_tnx(module, m_observed_tnx, &m_auto->v, 0);

		uint64_t nn = params_glwe->nn;
		pvdai_znx_automorphism(module, &(PvdaZnx){.nn = m_expected_tnx->nn, .ptr = (int64_t*)m_expected_tnx->ptr},
		                       &(PvdaZnx){.nn = m_univ_tnx->nn, .ptr = (int64_t*)m_univ_tnx->ptr}, auto_p);

		// Not the real noise bound, but it seems like either the info_bits estimation
		// is more conservative than usually needed
		int64_t decomp_noise_bits = info_bits_half_prod(params_glwe, params_gadget);

		assert_tnx_close_enough_vec(m_observed_tnx->ptr, m_expected_tnx->ptr, nn, decomp_noise_bits);
	}

	pvda_glwe_sk_free(sk);
	pvda_glwe_sk_prep_free(sk_prep);
	pvda_autokey_free(automorphism_key);

	pvda_tnx_free(m_univ_tnx);
	pvda_tnx_free(m_observed_tnx);
	pvda_tnx_free(m_expected_tnx);
	pvda_glwe_free(glwe_ct);
	pvda_glwe_free(glwe_norm);
	pvda_glwe_free(glwe_res);

	pvda_biv_free(m_auto);

	DELETE_PVDA_PARAMS_GGSWGAD;
}
