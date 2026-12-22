#include <float.h>

#include "adapter/backend_internal.h"
#include "pvda/glwe/dft.h"
#include "pvda/glwe/params.h"
#include "pvda/glwe/sk.h"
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
static void check_encryption(PvdaTstParams* param)
{
	INIT_PVDA_PARAMS_GLWE(param);

	double biv_epsilon         = pvda_test_glwe_epsilon(params_glwe);
	double err_length          = 3 * noise.sigma + 2 * (biv_epsilon + DBL_EPSILON);
	double critical_err_length = 5 * noise.sigma + 2 * (biv_epsilon + DBL_EPSILON);

	//! Variables
	PvdaGlweSk* sk                   = pvda_glwe_sk_new(params_glwe);
	PvdaGlweSkPrep* sk_prep          = pvda_glwe_sk_prep_new(module, params_glwe);
	PvdaBiv* m                       = pvda_biv_new(module, params_glwe->nb_limbs_mask, params_glwe->log2_base);
	PvdaRnx* m_univ_RnX              = pvda_rnx_new(params_glwe->nn);
	PvdaGlwe* glwe_observed          = pvda_glwe_new(module, params_glwe);
	PvdaBiv* phase_observed          = pvda_biv_new(module, params_glwe->nb_limbs_mask, params_glwe->log2_base);
	PvdaRnx* phase_observed_univ_RnX = pvda_rnx_new(params_glwe->nn);

	//Draw key and message
	pvda_glwe_sk_sample_uniform(pvda_test_rng(), sk, 3);
	pvda_glwe_sk_prepare(module, sk_prep, sk);
	pvda_biv_sample_uniform(module, pvda_test_rng(), &m->v);

	// Get the message in univariate RnX form for expected result
	pvda_biv_to_rnx(module, m_univ_RnX, &m->v, 0);

	// Encrypt and decrypt the message
	pvda_glwe_encrypt(module, pvda_test_rng(), &glwe_observed->v, sk_prep, &m->v, &noise);
	pvda_glwe_decrypt(module, &phase_observed->v, sk_prep, &glwe_observed->v);
	pvda_biv_to_rnx(module, phase_observed_univ_RnX, &phase_observed->v, 0);

	pvda_assert_polynomial_distance(params_glwe, phase_observed_univ_RnX, m_univ_RnX, err_length, critical_err_length);

	pvda_rnx_free(phase_observed_univ_RnX);
	pvda_biv_free(phase_observed);
	pvda_glwe_free(glwe_observed);
	pvda_rnx_free(m_univ_RnX);
	pvda_biv_free(m);
	pvda_glwe_sk_free(sk);
	pvda_glwe_sk_prep_free(sk_prep);

	DELETE_PVDA_PARAMS_GLWE;
}

PVDA_TEST_P(glwe_secret_masking, small_error, PvdaTstParams, default_params_fn) { check_encryption(param); }

PVDA_TEST_P(glwe_secret_masking, full_scale, PvdaTstParams, full_scale_params_fn) { check_encryption(param); }

/**
 * @brief Test glwe_encrypt_priv. In this test, the message is drawn in Rn[X],
 * ie. there is a 2^(-l*kappa) loss of precision for the message, going from Rn[X] to Zn[X,Y].
 * Moreover, the error is small enough to not affect the bivariate message.
 */
PVDA_TEST_P(glwe_secret_masking, uniform_RnX_message, PvdaTstParams, default_params_fn)
{
	INIT_PVDA_PARAMS_GLWE(param);

	double biv_epsilon         = pvda_test_glwe_epsilon(params_glwe);
	double err_length          = 3 * noise.sigma + 2 * (biv_epsilon + DBL_EPSILON);
	double critical_err_length = 5 * noise.sigma + 2 * (biv_epsilon + DBL_EPSILON);

	//! Variables
	PvdaGlweSk* sk                   = pvda_glwe_sk_new(params_glwe);
	PvdaGlweSkPrep* sk_prep          = pvda_glwe_sk_prep_new(module, params_glwe);
	PvdaBiv* m                       = pvda_biv_new(module, params_glwe->nb_limbs_mask, params_glwe->log2_base);
	PvdaRnx* m_univ_RnX              = pvda_rnx_new(params_glwe->nn);
	PvdaGlwe* glwe_observed          = pvda_glwe_new(module, params_glwe);
	PvdaBiv* phase_observed          = pvda_biv_new(module, params_glwe->nb_limbs_mask, params_glwe->log2_base);
	PvdaRnx* phase_observed_univ_RnX = pvda_rnx_new(params_glwe->nn);

	//Draw message (in RnX) and key
	pvda_glwe_sk_sample_uniform(pvda_test_rng(), sk, 3);
	pvda_glwe_sk_prepare(module, sk_prep, sk);
	rnx_random_vec(m_univ_RnX, params_glwe);
	//Encrypt said message
	pvda_rnx_to_biv(module, &m->v, m_univ_RnX, 0);
	pvda_glwe_encrypt(module, pvda_test_rng(), &glwe_observed->v, sk_prep, &m->v, &noise);
	pvda_glwe_decrypt(module, &phase_observed->v, sk_prep, &glwe_observed->v);
	pvda_biv_to_rnx(module, phase_observed_univ_RnX, &phase_observed->v, 0);

	pvda_assert_polynomial_distance(params_glwe, phase_observed_univ_RnX, m_univ_RnX, err_length, critical_err_length);

	pvda_rnx_free(phase_observed_univ_RnX);
	pvda_biv_free(phase_observed);
	pvda_glwe_free(glwe_observed);
	pvda_biv_free(m);
	pvda_rnx_free(m_univ_RnX);
	pvda_glwe_sk_free(sk);
	pvda_glwe_sk_prep_free(sk_prep);

	DELETE_PVDA_PARAMS_GLWE;
}
