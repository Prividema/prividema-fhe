#include <float.h>

#include "adapter/backend_internal.h"
#include "glwe_ciphertext.h"
#include "glwe_key.h"
#include "glwe_params.h"
#include "pvda/poly/biv.h"
#include "pvda/poly/sample.h"
#include "pvda/poly/univ.h"
#include "pvda_test.h"
#include "test_utils.h"

//! GGWS PART (begin)

/**
 * @brief Test glwe_secret_masking. In this test, the message is drawn in Zn[X,Y],
 * ie. there is no loss of precision for the message going from Rn[X] to Zn[X,Y].
 * Moreover, the error is small enough to not affect the message.
 */
PVDA_TEST_P(glwe_secret_masking, small_error, PvdaTstParams, default_params_fn)
{
	INIT_PVDA_PARAMS_GLWE(param);

	double biv_epsilon         = glwe_bivariate_epsilon(params_glwe);
	double err_length          = 3 * sigma + 2 * (biv_epsilon + DBL_EPSILON);
	double critical_err_length = 5 * sigma + 2 * (biv_epsilon + DBL_EPSILON);

	//! Variables
	GLWESecretKey* sk                = new_glwe_secret_key(params_glwe);
	GLWESecretKeyPrepared* sk_prep   = new_glwe_secret_key_prepared(module, params_glwe);
	PvdaBiv* m                       = pvda_biv_new(module, glwe_params_l_a(params_glwe), params_glwe->kappa);
	PvdaRnx* m_univ_RnX              = pvda_rnx_new(params_glwe->nn);
	PvdaBiv* phase                   = pvda_biv_new(module, glwe_params_l_a(params_glwe), params_glwe->kappa);
	GLWECiphertext* glwe_observed    = new_glwe(params_glwe);
	PvdaBiv* phase_observed          = pvda_biv_new(module, glwe_params_l_a(params_glwe), params_glwe->kappa);
	PvdaRnx* phase_observed_univ_RnX = pvda_rnx_new(params_glwe->nn);

	//Draw key and message
	glwe_sk_random_uniform(module, sk, 3);
	glwe_sk_prepare(module, sk_prep, sk);
	pvda_biv_sample_uniform(module, pvdai_backend_get_rng(module), &m->v);

	// Get the message in univariate RnX form for expected result
	pvda_biv_to_rnx(module, m_univ_RnX, &m->v, 0);

	// Encrypt and decrypt the message
	pvda_glwe_sample_noise(module, params_glwe, &phase->v);
	pvda_biv_add(module, &phase->v, &phase->v, &m->v);
	glwe_secret_encrypt_phase(module, glwe_observed, sk_prep, &phase->v);
	glwe_secret_decrypt(module, &phase_observed->v, sk_prep, glwe_observed);
	pvda_biv_to_rnx(module, phase_observed_univ_RnX, &phase_observed->v, 0);

	pvda_assert_polynomial_distance(params_glwe, phase_observed_univ_RnX, m_univ_RnX, err_length, critical_err_length);

	pvda_rnx_free(phase_observed_univ_RnX);
	pvda_biv_free(phase_observed);
	delete_glwe(glwe_observed);
	pvda_biv_free(phase);
	pvda_rnx_free(m_univ_RnX);
	pvda_biv_free(m);
	delete_glwe_secret_key(sk);
	delete_glwe_secret_key_prepared(sk_prep);

	DELETE_PVDA_PARAMS_GLWE;
}

/**
 * @brief Test glwe_encrypt_priv. In this test, the message is drawn in Rn[X],
 * ie. there is a 2^(-l*kappa) loss of precision for the message, going from Rn[X] to Zn[X,Y].
 * Moreover, the error is small enough to not affect the bivariate message.
 */
PVDA_TEST_P(glwe_secret_masking, uniform_RnX_message, PvdaTstParams, default_params_fn)
{
	INIT_PVDA_PARAMS_GLWE(param);

	double biv_epsilon         = glwe_bivariate_epsilon(params_glwe);
	double err_length          = 3 * sigma + 2 * (biv_epsilon + DBL_EPSILON);
	double critical_err_length = 5 * sigma + 2 * (biv_epsilon + DBL_EPSILON);

	//! Variables
	GLWESecretKey* sk                = new_glwe_secret_key(params_glwe);
	GLWESecretKeyPrepared* sk_prep   = new_glwe_secret_key_prepared(module, params_glwe);
	PvdaBiv* m                       = pvda_biv_new(module, glwe_params_l_a(params_glwe), params_glwe->kappa);
	PvdaRnx* m_univ_RnX              = pvda_rnx_new(params_glwe->nn);
	PvdaBiv* phase                   = pvda_biv_new(module, glwe_params_l_a(params_glwe), params_glwe->kappa);
	GLWECiphertext* glwe_observed    = new_glwe(params_glwe);
	PvdaBiv* phase_observed          = pvda_biv_new(module, glwe_params_l_a(params_glwe), params_glwe->kappa);
	PvdaRnx* phase_observed_univ_RnX = pvda_rnx_new(params_glwe->nn);

	//Draw message (in RnX) and key
	glwe_sk_random_uniform(module, sk, 3);
	glwe_sk_prepare(module, sk_prep, sk);
	rnx_random_vec(module, m_univ_RnX, params_glwe);
	//Encrypt said message
	pvda_rnx_to_biv(module, &m->v, m_univ_RnX, 0);
	pvda_glwe_sample_noise(module, params_glwe, &phase->v);
	pvda_biv_add(module, &phase->v, &phase->v, &m->v);
	glwe_secret_encrypt_phase(module, glwe_observed, sk_prep, &phase->v);
	glwe_secret_decrypt(module, &phase_observed->v, sk_prep, glwe_observed);
	pvda_biv_to_rnx(module, phase_observed_univ_RnX, &phase_observed->v, 0);

	pvda_assert_polynomial_distance(params_glwe, phase_observed_univ_RnX, m_univ_RnX, err_length, critical_err_length);

	pvda_rnx_free(phase_observed_univ_RnX);
	pvda_biv_free(phase_observed);
	delete_glwe(glwe_observed);
	pvda_biv_free(phase);
	pvda_biv_free(m);
	pvda_rnx_free(m_univ_RnX);
	delete_glwe_secret_key(sk);
	delete_glwe_secret_key_prepared(sk_prep);

	DELETE_PVDA_PARAMS_GLWE;
}
