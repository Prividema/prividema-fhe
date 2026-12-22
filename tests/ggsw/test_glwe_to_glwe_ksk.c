
#include <float.h>
#include <stdint.h>

#include "adapter/backend_internal.h"
#include "ggsw_utils.h"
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

PVDA_TEST_P(glwe_ksk, no_noise, PvdaTstParams, default_params_fn)
{
	INIT_PVDA_PARAMS_GGSWGAD(param);

	noise.sigma = 0;

	PvdaGlweSk* sk              = pvda_glwe_sk_new(params_glwe);
	PvdaGlweSkPrep* sk_prep     = pvda_glwe_sk_prep_new(module, params_glwe);
	PvdaGlweSk* new_sk          = pvda_glwe_sk_new(params_glwe);
	PvdaGlweSkPrep* new_sk_prep = pvda_glwe_sk_prep_new(module, params_glwe);
	PvdaKsk* glwe_ksk           = pvda_ksk_new(module, params_gadget);

	PvdaTnx* m_univ_tnx     = pvda_tnx_new(params_glwe->nn);
	PvdaTnx* m_observed_tnx = pvda_tnx_new(params_glwe->nn);
	PvdaBiv* m_auto         = pvda_biv_new(module, params_glwe->nb_limbs_mask, params_glwe->log2_base);
	PvdaGlwe* glwe_ct       = pvda_glwe_new(module, params_glwe);
	PvdaGlwe* glwe_res      = pvda_glwe_new(module, params_glwe);
	PvdaGlwe* glwe_norm     = pvda_glwe_new(module, params_glwe);

	pvda_glwe_sk_sample_uniform(pvda_test_rng(module), sk, 1);
	pvda_glwe_sk_prepare(module, sk_prep, sk);

	pvda_glwe_sk_sample_uniform(pvda_test_rng(module), new_sk, 1);
	pvda_glwe_sk_prepare(module, new_sk_prep, new_sk);

	pvda_znx_sample_uniform_pow2(pvda_test_rng(module),
	                             &(PvdaZnx){.nn = m_univ_tnx->nn, .ptr = (int64_t*)m_univ_tnx->ptr}, 64);
	pvda_test_glwe_encrypt_tnx(module, &glwe_ct->v, sk_prep, m_univ_tnx, &noise);

	PVDA_ASSERT(pvda_ksk_keygen(module, pvda_test_rng(module), glwe_ksk, new_sk_prep, sk_prep, &noise) == 0);

	PVDA_ASSERT(pvda_glwe_keyswitch(module, &glwe_res->v, &glwe_ct->v, glwe_ksk) == 0);
	pvda_glwe_normalize(module, &glwe_norm->v, &glwe_res->v);

	pvda_glwe_decrypt(module, &m_auto->v, new_sk_prep, &glwe_norm->v);
	pvda_biv_to_tnx(module, m_observed_tnx, &m_auto->v, 0);

	uint64_t nn = params_glwe->nn;

	int64_t decomp_noise_bits = info_bits_half_prod(params_glwe, params_gadget);

	assert_tnx_close_enough_vec(m_observed_tnx->ptr, m_univ_tnx->ptr, nn, decomp_noise_bits);

	pvda_glwe_sk_free(sk);
	pvda_glwe_sk_prep_free(sk_prep);
	pvda_glwe_sk_free(new_sk);
	pvda_glwe_sk_prep_free(new_sk_prep);
	pvda_ksk_free(glwe_ksk);

	pvda_tnx_free(m_univ_tnx);
	pvda_tnx_free(m_observed_tnx);
	pvda_glwe_free(glwe_ct);
	pvda_glwe_free(glwe_norm);
	pvda_glwe_free(glwe_res);

	pvda_biv_free(m_auto);

	DELETE_PVDA_PARAMS_GGSWGAD;
}

PVDA_TEST_P(glwe_ksk, noise, PvdaTstParams, default_params_fn)
{
	INIT_PVDA_PARAMS_GGSWGAD(param);

	PvdaGlweSk* sk              = pvda_glwe_sk_new(params_glwe);
	PvdaGlweSkPrep* sk_prep     = pvda_glwe_sk_prep_new(module, params_glwe);
	PvdaGlweSk* new_sk          = pvda_glwe_sk_new(params_glwe);
	PvdaGlweSkPrep* new_sk_prep = pvda_glwe_sk_prep_new(module, params_glwe);
	PvdaKsk* glwe_ksk           = pvda_ksk_new(module, params_gadget);

	PvdaTnx* m_univ_tnx     = pvda_tnx_new(params_glwe->nn);
	PvdaTnx* m_observed_tnx = pvda_tnx_new(params_glwe->nn);
	PvdaBiv* m_auto         = pvda_biv_new(module, params_glwe->nb_limbs_mask, params_glwe->log2_base);
	PvdaGlwe* glwe_ct       = pvda_glwe_new(module, params_glwe);
	PvdaGlwe* glwe_res      = pvda_glwe_new(module, params_glwe);
	PvdaGlwe* glwe_norm     = pvda_glwe_new(module, params_glwe);

	pvda_glwe_sk_sample_uniform(pvda_test_rng(module), sk, 1);
	pvda_glwe_sk_prepare(module, sk_prep, sk);

	pvda_glwe_sk_sample_uniform(pvda_test_rng(module), new_sk, 1);
	pvda_glwe_sk_prepare(module, new_sk_prep, new_sk);

	pvda_znx_sample_uniform_pow2(pvda_test_rng(module),
	                             &(PvdaZnx){.nn = m_univ_tnx->nn, .ptr = (int64_t*)m_univ_tnx->ptr}, 64);
	pvda_test_glwe_encrypt_tnx(module, &glwe_ct->v, sk_prep, m_univ_tnx, &noise);

	PVDA_ASSERT(pvda_ksk_keygen(module, pvda_test_rng(module), glwe_ksk, new_sk_prep, sk_prep, &noise) == 0);

	PVDA_ASSERT(pvda_glwe_keyswitch(module, &glwe_res->v, &glwe_ct->v, glwe_ksk) == 0);
	pvda_glwe_normalize(module, &glwe_norm->v, &glwe_res->v);

	pvda_glwe_decrypt(module, &m_auto->v, new_sk_prep, &glwe_norm->v);
	pvda_biv_to_tnx(module, m_observed_tnx, &m_auto->v, 0);

	uint64_t nn = params_glwe->nn;

	//Not the real bound (it should be looser), but it is enough for now
	int64_t decomp_noise_bits = info_bits_half_prod(params_glwe, params_gadget);

	assert_tnx_close_enough_vec(m_observed_tnx->ptr, m_univ_tnx->ptr, nn, decomp_noise_bits);

	pvda_glwe_sk_free(sk);
	pvda_glwe_sk_prep_free(sk_prep);
	pvda_glwe_sk_free(new_sk);
	pvda_glwe_sk_prep_free(new_sk_prep);
	pvda_ksk_free(glwe_ksk);

	pvda_tnx_free(m_univ_tnx);
	pvda_tnx_free(m_observed_tnx);
	pvda_glwe_free(glwe_ct);
	pvda_glwe_free(glwe_norm);
	pvda_glwe_free(glwe_res);

	pvda_biv_free(m_auto);

	DELETE_PVDA_PARAMS_GGSWGAD;
}
