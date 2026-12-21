
#include <float.h>
#include <stdint.h>

#include "bivariate_polynomial.h"
#include "core/glwe/glwe_arithmetic.h"
#include "core/glwe/glwe_ciphertext.h"
#include "core/glwe/glwe_key.h"
#include "glwe_key.h"
#include "glwe_params.h"
#include "glwegadget_arithmetic.h"
#include "glwegadget_key.h"
#include "glwegadget_utils.h"
#include "pvda_test.h"
#include "random_polynomial.h"
#include "test_utils.h"
#include "univariate_polynomial.h"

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

	PolyUnivTnX* m_univ_tnx     = new_univ_tnx(params_glwe);
	PolyUnivTnX* m_observed_tnx = new_univ_tnx(params_glwe);
	PolyBiv* m_auto             = new_biv(params_glwe);
	GLWECiphertext* glwe_ct     = new_glwe(params_glwe);
	GLWECiphertext* glwe_res    = new_glwe(params_glwe);
	GLWECiphertext* glwe_norm   = new_glwe(params_glwe);

	glwe_sk_random_uniform(module, sk, 1);
	glwe_sk_prepare(module, sk_prep, sk);

	glwe_sk_random_uniform(module, new_sk, 1);
	glwe_sk_prepare(module, new_sk_prep, new_sk);

	univ_znx_random_uniform_pow2(module, (int64_t*)m_univ_tnx, params_glwe->nn, 64);
	glwe_secret_encrypt_tnx(module, glwe_ct, sk_prep, m_univ_tnx);

	glwe_ksk_generate(module, glwe_ksk, new_sk_prep, sk_prep);

	glwe_to_glwe_keyswitch(module, glwe_res, glwe_ksk, glwe_ct);
	glwe_normalize(module, glwe_norm, glwe_res);

	glwe_secret_decrypt(module, m_auto, new_sk_prep, glwe_norm);
	biv_to_univ_tnx(params_glwe, m_observed_tnx, m_auto, 0);

	uint64_t nn = params_glwe->nn;

	int64_t decomp_noise_bits = info_bits_half_prod(params_glwe, params_glwegadget);

	assert_tnx_close_enough_vec(m_observed_tnx, m_univ_tnx, nn, decomp_noise_bits);

	delete_glwe_secret_key(sk);
	delete_glwe_secret_key_prepared(sk_prep);
	delete_glwe_secret_key(new_sk);
	delete_glwe_secret_key_prepared(new_sk_prep);
	delete_glwe_ksk(glwe_ksk);

	delete_univ_tnx(m_univ_tnx);
	delete_univ_tnx(m_observed_tnx);
	delete_glwe(glwe_ct);
	delete_glwe(glwe_norm);
	delete_glwe(glwe_res);

	delete_biv(m_auto);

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

	PolyUnivTnX* m_univ_tnx     = new_univ_tnx(params_glwe);
	PolyUnivTnX* m_observed_tnx = new_univ_tnx(params_glwe);
	PolyBiv* m_auto             = new_biv(params_glwe);
	GLWECiphertext* glwe_ct     = new_glwe(params_glwe);
	GLWECiphertext* glwe_res    = new_glwe(params_glwe);
	GLWECiphertext* glwe_norm   = new_glwe(params_glwe);

	glwe_sk_random_uniform(module, sk, 1);
	glwe_sk_prepare(module, sk_prep, sk);

	glwe_sk_random_uniform(module, new_sk, 1);
	glwe_sk_prepare(module, new_sk_prep, new_sk);

	univ_znx_random_uniform_pow2(module, (int64_t*)m_univ_tnx, params_glwe->nn, 64);
	glwe_secret_encrypt_tnx(module, glwe_ct, sk_prep, m_univ_tnx);

	glwe_ksk_generate(module, glwe_ksk, new_sk_prep, sk_prep);

	glwe_to_glwe_keyswitch(module, glwe_res, glwe_ksk, glwe_ct);
	glwe_normalize(module, glwe_norm, glwe_res);

	glwe_secret_decrypt(module, m_auto, new_sk_prep, glwe_norm);
	biv_to_univ_tnx(params_glwe, m_observed_tnx, m_auto, 0);

	uint64_t nn = params_glwe->nn;

	//Not the real bound (it should be looser), but it is enough for now
	int64_t decomp_noise_bits = info_bits_half_prod(params_glwe, params_glwegadget);

	assert_tnx_close_enough_vec(m_observed_tnx, m_univ_tnx, nn, decomp_noise_bits);

	delete_glwe_secret_key(sk);
	delete_glwe_secret_key_prepared(sk_prep);
	delete_glwe_secret_key(new_sk);
	delete_glwe_secret_key_prepared(new_sk_prep);
	delete_glwe_ksk(glwe_ksk);

	delete_univ_tnx(m_univ_tnx);
	delete_univ_tnx(m_observed_tnx);
	delete_glwe(glwe_ct);
	delete_glwe(glwe_norm);
	delete_glwe(glwe_res);

	delete_biv(m_auto);

	DELETE_PVDA_PARAMS_GGSWGAD;
}
