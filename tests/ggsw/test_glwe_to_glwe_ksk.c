
#include <float.h>
#include <stdint.h>

#include "adapter/backend_internal.h"
#include "core/glwe/glwe_arithmetic.h"
#include "core/glwe/glwe_ciphertext.h"
#include "core/glwe/glwe_key.h"
#include "glwe_key.h"
#include "glwe_params.h"
#include "glwegadget_arithmetic.h"
#include "glwegadget_key.h"
#include "glwegadget_utils.h"
#include "pvda/poly/biv.h"
#include "pvda/poly/sample.h"
#include "pvda/poly/univ.h"
#include "pvda_test.h"
#include "test_utils.h"

PVDA_TEST_P(glwe_ksk, no_noise, PvdaTstParams, default_params_fn)
{
	INIT_PVDA_PARAMS_GGSWGAD(param);

	params_glwe->fast_uniform_nb_bits = 0;
	sigma                             = 0;

	GLWESecretKey* sk                  = new_glwe_secret_key(params_glwe);
	GLWESecretKeyPrepared* sk_prep     = new_glwe_secret_key_prepared(module, params_glwe);
	GLWESecretKey* new_sk              = new_glwe_secret_key(params_glwe);
	GLWESecretKeyPrepared* new_sk_prep = new_glwe_secret_key_prepared(module, params_glwe);
	GLWEKSK* glwe_ksk                  = new_glwe_ksk(module, params_glwegadget);

	PvdaTnx* m_univ_tnx       = pvda_tnx_new(params_glwe->nn);
	PvdaTnx* m_observed_tnx   = pvda_tnx_new(params_glwe->nn);
	PvdaBiv* m_auto           = pvda_biv_new(module, glwe_params_l_a(params_glwe), params_glwe->kappa);
	GLWECiphertext* glwe_ct   = new_glwe(params_glwe);
	GLWECiphertext* glwe_res  = new_glwe(params_glwe);
	GLWECiphertext* glwe_norm = new_glwe(params_glwe);

	glwe_sk_random_uniform(module, sk, 1);
	glwe_sk_prepare(module, sk_prep, sk);

	glwe_sk_random_uniform(module, new_sk, 1);
	glwe_sk_prepare(module, new_sk_prep, new_sk);

	pvda_znx_sample_uniform_pow2(pvdai_backend_get_rng(module),
	                             &(PvdaZnx){.nn = m_univ_tnx->nn, .ptr = (int64_t*)m_univ_tnx->ptr}, 64);
	glwe_secret_encrypt_tnx(module, glwe_ct, sk_prep, m_univ_tnx);

	glwe_ksk_generate(module, glwe_ksk, new_sk_prep, sk_prep);

	glwe_to_glwe_keyswitch(module, glwe_res, glwe_ksk, glwe_ct);
	glwe_normalize(module, glwe_norm, glwe_res);

	glwe_secret_decrypt(module, &m_auto->v, new_sk_prep, glwe_norm);
	pvda_biv_to_tnx(module, m_observed_tnx, &m_auto->v, 0);

	uint64_t nn = params_glwe->nn;

	int64_t decomp_noise_bits = info_bits_half_prod(params_glwe, params_glwegadget);

	assert_tnx_close_enough_vec(m_observed_tnx->ptr, m_univ_tnx->ptr, nn, decomp_noise_bits);

	delete_glwe_secret_key(sk);
	delete_glwe_secret_key_prepared(sk_prep);
	delete_glwe_secret_key(new_sk);
	delete_glwe_secret_key_prepared(new_sk_prep);
	delete_glwe_ksk(glwe_ksk);

	pvda_tnx_free(m_univ_tnx);
	pvda_tnx_free(m_observed_tnx);
	delete_glwe(glwe_ct);
	delete_glwe(glwe_norm);
	delete_glwe(glwe_res);

	pvda_biv_free(m_auto);

	DELETE_PVDA_PARAMS_GGSWGAD;
}

PVDA_TEST_P(glwe_ksk, noise, PvdaTstParams, default_params_fn)
{
	INIT_PVDA_PARAMS_GGSWGAD(param);

	GLWESecretKey* sk                  = new_glwe_secret_key(params_glwe);
	GLWESecretKeyPrepared* sk_prep     = new_glwe_secret_key_prepared(module, params_glwe);
	GLWESecretKey* new_sk              = new_glwe_secret_key(params_glwe);
	GLWESecretKeyPrepared* new_sk_prep = new_glwe_secret_key_prepared(module, params_glwe);
	GLWEKSK* glwe_ksk                  = new_glwe_ksk(module, params_glwegadget);

	PvdaTnx* m_univ_tnx       = pvda_tnx_new(params_glwe->nn);
	PvdaTnx* m_observed_tnx   = pvda_tnx_new(params_glwe->nn);
	PvdaBiv* m_auto           = pvda_biv_new(module, glwe_params_l_a(params_glwe), params_glwe->kappa);
	GLWECiphertext* glwe_ct   = new_glwe(params_glwe);
	GLWECiphertext* glwe_res  = new_glwe(params_glwe);
	GLWECiphertext* glwe_norm = new_glwe(params_glwe);

	glwe_sk_random_uniform(module, sk, 1);
	glwe_sk_prepare(module, sk_prep, sk);

	glwe_sk_random_uniform(module, new_sk, 1);
	glwe_sk_prepare(module, new_sk_prep, new_sk);

	pvda_znx_sample_uniform_pow2(pvdai_backend_get_rng(module),
	                             &(PvdaZnx){.nn = m_univ_tnx->nn, .ptr = (int64_t*)m_univ_tnx->ptr}, 64);
	glwe_secret_encrypt_tnx(module, glwe_ct, sk_prep, m_univ_tnx);

	glwe_ksk_generate(module, glwe_ksk, new_sk_prep, sk_prep);

	glwe_to_glwe_keyswitch(module, glwe_res, glwe_ksk, glwe_ct);
	glwe_normalize(module, glwe_norm, glwe_res);

	glwe_secret_decrypt(module, &m_auto->v, new_sk_prep, glwe_norm);
	pvda_biv_to_tnx(module, m_observed_tnx, &m_auto->v, 0);

	uint64_t nn = params_glwe->nn;

	//Not the real bound (it should be looser), but it is enough for now
	int64_t decomp_noise_bits = info_bits_half_prod(params_glwe, params_glwegadget);

	assert_tnx_close_enough_vec(m_observed_tnx->ptr, m_univ_tnx->ptr, nn, decomp_noise_bits);

	delete_glwe_secret_key(sk);
	delete_glwe_secret_key_prepared(sk_prep);
	delete_glwe_secret_key(new_sk);
	delete_glwe_secret_key_prepared(new_sk_prep);
	delete_glwe_ksk(glwe_ksk);

	pvda_tnx_free(m_univ_tnx);
	pvda_tnx_free(m_observed_tnx);
	delete_glwe(glwe_ct);
	delete_glwe(glwe_norm);
	delete_glwe(glwe_res);

	pvda_biv_free(m_auto);

	DELETE_PVDA_PARAMS_GGSWGAD;
}
