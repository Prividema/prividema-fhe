#include <float.h>
#include <math.h>
#include <stdint.h>
#include <string.h>

#include "adapter/backend_internal.h"
#include "common/math_internal.h"
#include "ggsw_params.h"
#include "glwegadget_ciphertext.h"
#include "glwegadget_utils.h"
#include "pvda/glwe/dft.h"
#include "pvda/glwe/params.h"
#include "pvda/glwe/sk.h"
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

	double biv_epsilon         = pvda_test_glwe_epsilon(params_glwe);
	double err_length          = biv_epsilon + 3 * noise.sigma + 3 * DBL_EPSILON;
	double critical_err_length = biv_epsilon + 5 * noise.sigma + 5 * DBL_EPSILON;
	PVDA_TEST_LOG("error length = %e", err_length);

	PvdaGlweSk* sk                   = pvda_glwe_sk_new(params_glwe);
	PvdaGlweSkPrep* sk_prep          = pvda_glwe_sk_prep_new(module, params_glwe);
	GLWEGadgetCiphertext* glwegadget = new_glwegadget(params_glwegadget);
	PvdaZnx* m_univ                  = pvda_znx_new(params_glwe->nn);

	// Draws the message
	pvda_glwe_sk_sample_uniform(pvda_test_rng(module), sk, 3);
	pvda_glwe_sk_prepare(module, sk_prep, sk);
	pvda_znx_sample_uniform_pow2(pvda_test_rng(module), m_univ, params_glwe->log2_base);

	glwegadget_secret_encrypt(module, glwegadget, sk_prep, m_univ, &noise);

	check_glwegadget(module, glwegadget, sk_prep, m_univ, err_length, critical_err_length);

	// Clean up
	pvda_glwe_sk_free(sk);
	pvda_znx_free(m_univ);
	delete_glwegadget(glwegadget);
	pvda_glwe_sk_prep_free(sk_prep);

	DELETE_PVDA_PARAMS_GGSWGAD;
}

PVDA_TEST_P(glwegadgetpacked_encrypt, works, PvdaTstParams, default_params_fn)
{
	INIT_PVDA_PARAMS_GGSWGAD(param);

	double biv_epsilon         = pvda_test_glwe_epsilon(params_glwe);
	double err_length          = biv_epsilon + 3 * noise.sigma + 3 * DBL_EPSILON;
	double critical_err_length = biv_epsilon + 5 * noise.sigma + 5 * DBL_EPSILON;
	PVDA_TEST_LOG("error length = %e", err_length);

	PvdaGlweSk* sk          = pvda_glwe_sk_new(params_glwe);
	PvdaGlweSkPrep* sk_prep = pvda_glwe_sk_prep_new(module, params_glwe);
	PvdaZnx* m_univ         = pvda_znx_new(params_glwe->nn);

	PvdaBiv* phase_computed          = pvda_biv_new(module, params_glwe->nb_limbs_mask, params_glwe->log2_base);
	PvdaRnx* phase_observed_univ_rnx = pvda_rnx_new(params_glwe->nn);
	PvdaRnx* phase_expected_univ_rnx = pvda_rnx_new(params_glwe->nn);

	PvdaGlwe* glwe_ct = pvda_glwe_new(module, params_glwe);

	const int D = 16;
	// Draws the message
	pvda_glwe_sk_sample_uniform(pvda_test_rng(module), sk, 3);
	pvda_glwe_sk_prepare(module, sk_prep, sk);
	memset(m_univ->ptr, 0, m_univ->nn * sizeof(*m_univ->ptr));
	pvda_znx_sample_uniform_pow2(pvda_test_rng(module), m_univ, params_glwe->log2_base);

	glwegadget_packed_secret_encrypt(module, &glwe_ct->v, params_glwegadget, sk_prep, m_univ, D, &noise);

	pvda_glwe_decrypt(module, &phase_computed->v, sk_prep, &glwe_ct->v);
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
	pvda_glwe_free(glwe_ct);
	pvda_glwe_sk_prep_free(sk_prep);
	pvda_glwe_sk_free(sk);

	DELETE_PVDA_PARAMS_GGSWGAD;
}
