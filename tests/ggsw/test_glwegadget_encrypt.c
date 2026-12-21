#include <float.h>
#include <math.h>
#include <stdint.h>
#include <string.h>

#include "bivariate_polynomial.h"
#include "common/math_internal.h"
#include "ggsw_params.h"
#include "glwe_ciphertext.h"
#include "glwe_key.h"
#include "glwe_params.h"
#include "glwegadget_ciphertext.h"
#include "glwegadget_utils.h"
#include "pvda_test.h"
#include "random_polynomial.h"
#include "test_utils.h"
#include "univariate_polynomial.h"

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
	PolyUnivZnx* m_univ              = new_univ_znx(params_glwe);

	// Draws the message
	glwe_sk_random_uniform(module, sk, 3);
	glwe_sk_prepare(module, sk_prep, sk);
	univ_znx_random_uniform_pow2(module, m_univ, params_glwe->nn, params_glwe->kappa);

	glwegadget_secret_encrypt(module, glwegadget, sk_prep, m_univ);

	check_glwegadget(module, glwegadget, sk_prep, m_univ, err_length, critical_err_length);

	// Clean up
	delete_glwe_secret_key(sk);
	delete_univ_znx(m_univ);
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
	PolyUnivZnx* m_univ            = new_univ_znx(params_glwe);

	PolyBiv* phase_computed              = new_biv(params_glwe);
	PolyUnivRnX* phase_observed_univ_rnx = new_univ_rnx(params_glwe);
	PolyUnivRnX* phase_expected_univ_rnx = new_univ_rnx(params_glwe);

	GLWECiphertext* glwe_ct = new_glwe(params_glwe);

	const int D = 16;
	// Draws the message
	glwe_sk_random_uniform(module, sk, 3);
	glwe_sk_prepare(module, sk_prep, sk);
	memset(m_univ, 0, univ_znx_bytes(params_glwe));
	univ_znx_random_uniform_pow2(module, m_univ, D, params_glwe->kappa);

	glwegadget_packed_secret_encrypt(module, glwe_ct, params_glwegadget, sk_prep, m_univ, D);

	glwe_secret_decrypt(module, phase_computed, sk_prep, glwe_ct);
	biv_to_univ_rnx(params_glwe, phase_observed_univ_rnx, phase_computed, 0);

	// Computes the expected result  m / 2^{kappa_tilde * i}
	memset(phase_expected_univ_rnx, 0, univ_rnx_bytes(params_glwe));
	int64_t divlog = pvdai_u64_get_log2_ceil(D * params_glwegadget->l_tilde);
	for (uint64_t i = 1; i <= params_glwegadget->l_tilde; ++i)
		for (uint64_t p = 0; p < D; p++)
			phase_expected_univ_rnx[(i - 1) * D + p] =
			    ldexp((double)m_univ[p], -(params_glwegadget->kappa_tilde * i + divlog));

	pvda_assert_polynomial_distance(params_glwe, phase_observed_univ_rnx, phase_expected_univ_rnx, err_length,
	                                critical_err_length);
	// Clean up
	delete_univ_rnx(phase_observed_univ_rnx);
	delete_biv(phase_computed);
	delete_univ_rnx(phase_expected_univ_rnx);
	delete_univ_znx(m_univ);
	delete_glwe(glwe_ct);
	delete_glwe_secret_key_prepared(sk_prep);
	delete_glwe_secret_key(sk);

	DELETE_PVDA_PARAMS_GGSWGAD;
}
