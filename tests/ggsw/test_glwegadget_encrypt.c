#include <float.h>
#include <math.h>
#include <stdint.h>
#include <string.h>

#include "adapter/backend_internal.h"
#include "common/math_internal.h"
#include "ggsw_params.h"
#include "glwe_ciphertext.h"
#include "glwe_key.h"
#include "glwe_params.h"
#include "glwegadget_ciphertext.h"
#include "glwegadget_utils.h"
#include "pvda/poly/biv.h"
#include "pvda/poly/sample.h"
#include "pvda/poly/univ.h"
#include "pvda_test.h"
#include "test_utils.h"

/**
 * @brief Tests ggsw_secret_encrpyt
 *
 */
PVDA_TEST_P(glwegadgetsenc, works, PvdaTstParams, default_params_fn)
{
	INIT_PVDA_PARAMS_GGSWGAD(param);

	double biv_epsilon         = glwe_bivariate_epsilon(params_glwe);
	double err_length          = biv_epsilon + 3 * sigma + 3 * DBL_EPSILON;
	double critical_err_length = biv_epsilon + 5 * sigma + 5 * DBL_EPSILON;
	PVDA_TEST_LOG("error length = %e", err_length);

	GLWESecretKey* sk                = new_glwe_secret_key(params_glwe);
	GLWESecretKeyPrepared* sk_prep   = new_glwe_secret_key_prepared(module, params_glwe);
	GLWEGadgetCiphertext* glwegadget = new_glwegadget(params_glwegadget);
	PvdaZnx* m_univ                  = pvda_znx_new(params_glwe->nn);

	// Draws the message
	glwe_sk_random_uniform(module, sk, 3);
	glwe_sk_prepare(module, sk_prep, sk);
	pvda_znx_sample_uniform_pow2(pvdai_backend_get_rng(module), m_univ, params_glwe->kappa);

	glwegadget_secret_encrypt(module, glwegadget, sk_prep, m_univ);

	check_glwegadget(module, glwegadget, sk_prep, m_univ, err_length, critical_err_length);

	// Clean up
	delete_glwe_secret_key(sk);
	pvda_znx_free(m_univ);
	delete_glwegadget(glwegadget);
	delete_glwe_secret_key_prepared(sk_prep);

	DELETE_PVDA_PARAMS_GGSWGAD;
}

PVDA_TEST_P(glwegadgetpacked_encrypt, works, PvdaTstParams, default_params_fn)
{
	INIT_PVDA_PARAMS_GGSWGAD(param);

	double biv_epsilon         = glwe_bivariate_epsilon(params_glwe);
	double err_length          = biv_epsilon + 3 * sigma + 3 * DBL_EPSILON;
	double critical_err_length = biv_epsilon + 5 * sigma + 5 * DBL_EPSILON;
	PVDA_TEST_LOG("error length = %e", err_length);

	GLWESecretKey* sk              = new_glwe_secret_key(params_glwe);
	GLWESecretKeyPrepared* sk_prep = new_glwe_secret_key_prepared(module, params_glwe);
	PvdaZnx* m_univ                = pvda_znx_new(params_glwe->nn);

	PvdaBiv* phase_computed          = pvda_biv_new(module, glwe_params_l_a(params_glwe), params_glwe->kappa);
	PvdaRnx* phase_observed_univ_rnx = pvda_rnx_new(params_glwe->nn);
	PvdaRnx* phase_expected_univ_rnx = pvda_rnx_new(params_glwe->nn);

	GLWECiphertext* glwe_ct = new_glwe(params_glwe);

	const int D = 16;
	// Draws the message
	glwe_sk_random_uniform(module, sk, 3);
	glwe_sk_prepare(module, sk_prep, sk);
	memset(m_univ->ptr, 0, m_univ->nn * sizeof(*m_univ->ptr));
	pvda_znx_sample_uniform_pow2(pvdai_backend_get_rng(module), m_univ, params_glwe->kappa);

	glwegadget_packed_secret_encrypt(module, glwe_ct, params_glwegadget, sk_prep, m_univ, D);

	glwe_secret_decrypt(module, &phase_computed->v, sk_prep, glwe_ct);
	pvda_biv_to_rnx(module, phase_observed_univ_rnx, &phase_computed->v, 0);

	// Computes the expected result  m / 2^{kappa_tilde * i}
	memset(phase_expected_univ_rnx->ptr, 0, phase_expected_univ_rnx->nn * sizeof(*phase_expected_univ_rnx->ptr));
	int64_t divlog = pvdai_u64_get_log2_ceil(D * params_glwegadget->l_tilde);
	for (uint64_t i = 1; i <= params_glwegadget->l_tilde; ++i)
		for (uint64_t p = 0; p < D; p++)
			phase_expected_univ_rnx->ptr[(i - 1) * D + p] =
			    ldexp((double)m_univ->ptr[p], -(params_glwegadget->kappa_tilde * i + divlog));

	pvda_assert_polynomial_distance(params_glwe, phase_observed_univ_rnx, phase_expected_univ_rnx, err_length,
	                                critical_err_length);
	// Clean up
	pvda_rnx_free(phase_observed_univ_rnx);
	pvda_biv_free(phase_computed);
	pvda_rnx_free(phase_expected_univ_rnx);
	pvda_znx_free(m_univ);
	delete_glwe(glwe_ct);
	delete_glwe_secret_key_prepared(sk_prep);
	delete_glwe_secret_key(sk);

	DELETE_PVDA_PARAMS_GGSWGAD;
}
