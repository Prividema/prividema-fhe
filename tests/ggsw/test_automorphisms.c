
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

PVDA_TEST_P(automorphism, generate_key, PvdaTstParams, default_params_fn)
{
	INIT_PVDA_PARAMS_GGSWGAD(param);

	GLWESecretKey* sk                     = new_glwe_secret_key(params_glwe);
	GLWESecretKeyPrepared* sk_prep        = new_glwe_secret_key_prepared(module, params_glwe);
	GLWEAutomorphismKey* automorphism_key = new_automorphism_key(module, params_glwegadget);

	glwe_sk_random_uniform(module, sk, 3);
	glwe_sk_prepare(module, sk_prep, sk);

	int c = glwe_automorphism_key_generate(module, automorphism_key, sk_prep, 7);

	PVDA_ASSERT(c == 0);
	delete_glwe_secret_key(sk);
	delete_glwe_secret_key_prepared(sk_prep);
	delete_automorphism_key(automorphism_key);
	DELETE_PVDA_PARAMS_GGSWGAD;
}

PVDA_TEST_P(automorphism, no_noise, PvdaTstParams, default_params_fn)
{
	INIT_PVDA_PARAMS_GGSWGAD(param);

	params_glwe->fast_uniform_nb_bits = 0;
	sigma                             = 0;

	GLWESecretKey* sk                     = new_glwe_secret_key(params_glwe);
	GLWESecretKeyPrepared* sk_prep        = new_glwe_secret_key_prepared(module, params_glwe);
	GLWEAutomorphismKey* automorphism_key = new_automorphism_key(module, params_glwegadget);

	PvdaTnx* m_univ_tnx       = pvda_tnx_new(params_glwe->nn);
	PvdaTnx* m_expected_tnx   = pvda_tnx_new(params_glwe->nn);
	PvdaTnx* m_observed_tnx   = pvda_tnx_new(params_glwe->nn);
	PvdaBiv* m_auto           = pvda_biv_new(module, glwe_params_l_a(params_glwe), params_glwe->kappa);
	GLWECiphertext* glwe_ct   = new_glwe(params_glwe);
	GLWECiphertext* glwe_res  = new_glwe(params_glwe);
	GLWECiphertext* glwe_norm = new_glwe(params_glwe);

	glwe_sk_random_uniform(module, sk, 1);
	glwe_sk_prepare(module, sk_prep, sk);

	pvda_znx_sample_uniform_pow2(pvdai_backend_get_rng(module),
	                             &(PvdaZnx){.nn = m_univ_tnx->nn, .ptr = (int64_t*)m_univ_tnx->ptr}, 64);
	glwe_secret_encrypt_tnx(module, glwe_ct, sk_prep, m_univ_tnx);

	int auto_ps[] = {1, 3, 5, 7, 9, 13, 21, 29, 45, 91, -1, -3};

	for (size_t i = 0; i < sizeof(auto_ps) / sizeof(auto_ps[0]); ++i)
	{
		int auto_p = auto_ps[i];
		glwe_automorphism_key_generate(module, automorphism_key, sk_prep, auto_p);

		glwegadget_automorphism(module, glwe_res, automorphism_key, glwe_ct);
		glwe_normalize(module, glwe_norm, glwe_res);

		glwe_secret_decrypt(module, &m_auto->v, sk_prep, glwe_norm);
		pvda_biv_to_tnx(module, m_observed_tnx, &m_auto->v, 0);

		pvdai_znx_automorphism(module, &(PvdaZnx){.nn = m_expected_tnx->nn, .ptr = (int64_t*)m_expected_tnx->ptr},
		                       &(PvdaZnx){.nn = m_univ_tnx->nn, .ptr = (int64_t*)m_univ_tnx->ptr}, auto_p);

		int64_t decomp_noise_bits = info_bits_half_prod(params_glwe, params_glwegadget);

		for (uint64_t p = 0; p < params_glwe->nn; ++p)
			assert_tnx_close_enough(m_observed_tnx->ptr[p], m_expected_tnx->ptr[p], decomp_noise_bits);
	}

	delete_glwe_secret_key(sk);
	delete_glwe_secret_key_prepared(sk_prep);
	delete_automorphism_key(automorphism_key);

	pvda_tnx_free(m_univ_tnx);
	pvda_tnx_free(m_observed_tnx);
	pvda_tnx_free(m_expected_tnx);
	delete_glwe(glwe_ct);
	delete_glwe(glwe_norm);
	delete_glwe(glwe_res);

	pvda_biv_free(m_auto);

	DELETE_PVDA_PARAMS_GGSWGAD;
}

PVDA_TEST_P(automorphism, noise, PvdaTstParams, default_params_fn)
{
	INIT_PVDA_PARAMS_GGSWGAD(param);

	GLWESecretKey* sk                     = new_glwe_secret_key(params_glwe);
	GLWESecretKeyPrepared* sk_prep        = new_glwe_secret_key_prepared(module, params_glwe);
	GLWEAutomorphismKey* automorphism_key = new_automorphism_key(module, params_glwegadget);

	PvdaTnx* m_univ_tnx       = pvda_tnx_new(params_glwe->nn);
	PvdaTnx* m_expected_tnx   = pvda_tnx_new(params_glwe->nn);
	PvdaTnx* m_observed_tnx   = pvda_tnx_new(params_glwe->nn);
	PvdaBiv* m_auto           = pvda_biv_new(module, glwe_params_l_a(params_glwe), params_glwe->kappa);
	GLWECiphertext* glwe_ct   = new_glwe(params_glwe);
	GLWECiphertext* glwe_res  = new_glwe(params_glwe);
	GLWECiphertext* glwe_norm = new_glwe(params_glwe);

	glwe_sk_random_uniform(module, sk, 1);
	glwe_sk_prepare(module, sk_prep, sk);

	pvda_znx_sample_uniform_pow2(pvdai_backend_get_rng(module),
	                             &(PvdaZnx){.nn = m_univ_tnx->nn, .ptr = (int64_t*)m_univ_tnx->ptr}, 64);
	glwe_secret_encrypt_tnx(module, glwe_ct, sk_prep, m_univ_tnx);

	int auto_ps[] = {1, 3, 5, 7, 9, 13, 21, 29, 45, 91, -1, -3};

	for (size_t i = 0; i < sizeof(auto_ps) / sizeof(auto_ps[0]); ++i)
	{
		int auto_p = auto_ps[i];
		glwe_automorphism_key_generate(module, automorphism_key, sk_prep, auto_p);

		glwegadget_automorphism(module, glwe_res, automorphism_key, glwe_ct);
		glwe_normalize(module, glwe_norm, glwe_res);

		glwe_secret_decrypt(module, &m_auto->v, sk_prep, glwe_norm);
		pvda_biv_to_tnx(module, m_observed_tnx, &m_auto->v, 0);

		uint64_t nn = params_glwe->nn;
		pvdai_znx_automorphism(module, &(PvdaZnx){.nn = m_expected_tnx->nn, .ptr = (int64_t*)m_expected_tnx->ptr},
		                       &(PvdaZnx){.nn = m_univ_tnx->nn, .ptr = (int64_t*)m_univ_tnx->ptr}, auto_p);

		// Not the real noise bound, but it seems like either the info_bits estimation
		// is more conservative than usually needed
		int64_t decomp_noise_bits = info_bits_half_prod(params_glwe, params_glwegadget);

		assert_tnx_close_enough_vec(m_observed_tnx->ptr, m_expected_tnx->ptr, nn, decomp_noise_bits);
	}

	delete_glwe_secret_key(sk);
	delete_glwe_secret_key_prepared(sk_prep);
	delete_automorphism_key(automorphism_key);

	pvda_tnx_free(m_univ_tnx);
	pvda_tnx_free(m_observed_tnx);
	pvda_tnx_free(m_expected_tnx);
	delete_glwe(glwe_ct);
	delete_glwe(glwe_norm);
	delete_glwe(glwe_res);

	pvda_biv_free(m_auto);

	DELETE_PVDA_PARAMS_GGSWGAD;
}
