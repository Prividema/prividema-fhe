#include <float.h>
#include <stdint.h>
#include <string.h>

#include "adapter/backend_internal.h"
#include "glwegadget_arithmetic.h"
#include "glwegadget_ciphertext.h"
#include "pvda/glwe/glwe.h"
#include "pvda/glwe/params.h"
#include "pvda/glwe/sk.h"
#include "pvda/poly/biv.h"
#include "pvda/poly/sample.h"
#include "pvda/poly/univ.h"
#include "pvda_test.h"
#include "test_utils.h"

PVDA_TEST_P(glwegadget_half_product, without_error, PvdaTstParams, default_params_fn)
{
	INIT_PVDA_PARAMS_GGSWGAD(param);

	noise.sigma = 0;

	double biv_epsilon = pvda_test_glwe_epsilon(params_glwe);
	double err_length =
	    params_glwe->nn * (2 * DBL_EPSILON + biv_epsilon) + 2 * params_glwe->nb_limbs_mask * biv_epsilon;
	double critical_err_length =
	    params_glwe->nn * (3 * DBL_EPSILON + biv_epsilon) + 2 * params_glwe->nb_limbs_mask * biv_epsilon;

	PvdaGlweSk* sk                         = pvda_glwe_sk_new(params_glwe);
	PvdaGlweSkPrep* sk_prep                = pvda_glwe_sk_prep_new(module, params_glwe);
	PvdaGlwe* glwe                         = pvda_glwe_new(module, params_glwe);
	GLWEGadgetCiphertext* glwegadget_ct    = new_glwegadget(params_glwegadget);
	GLWEGadgetCiphertextPrep* glwegad_prep = new_glwegadget_prep(module, params_glwegadget);
	PvdaZnx* u_univ                        = pvda_znx_new(params_glwe->nn);
	PvdaTnx* m_univ_tnx                    = pvda_tnx_new(params_glwe->nn);
	PvdaRnx* m_univ_rnx                    = pvda_rnx_new(params_glwe->nn);
	PvdaTnx* um_expected_tnx               = pvda_tnx_new(params_glwe->nn);
	PvdaRnx* um_expected_rnx               = pvda_rnx_new(params_glwe->nn);
	PvdaBiv* um_observed                   = pvda_biv_new(module, params_glwe->nb_limbs_mask, params_glwe->log2_base);
	PvdaRnx* um_observed_rnx               = pvda_rnx_new(params_glwe->nn);
	PvdaBiv* m                             = pvda_biv_new(module, params_glwe->nb_limbs_mask, params_glwe->log2_base);

	// Generate secret key
	pvda_glwe_sk_sample_uniform(pvda_test_rng(module), sk, 3);
	pvda_glwe_sk_prepare(module, sk_prep, sk);

	//Generate the public vector m and the data that will be in the gadget u
	pvda_znx_sample_uniform_pow2(pvda_test_rng(module), u_univ, 3);
	pvda_znx_sample_uniform_pow2(pvda_test_rng(module),
	                             &(PvdaZnx){.nn = m_univ_tnx->nn, .ptr = (int64_t*)m_univ_tnx->ptr}, 62);
	pvda_tnx_to_biv(module, &m->v, m_univ_tnx, 0);

	//Compute the (negacyclic) polynomial product of u*m
	memset(um_expected_tnx->ptr, 0, um_expected_tnx->nn * sizeof(*um_expected_tnx->ptr));
	for (uint64_t i = 0; i < params_glwe->nn; ++i)
		for (uint64_t j = 0; j < params_glwe->nn; ++j)
		{
			if (i + j < params_glwe->nn)
				um_expected_tnx->ptr[(i + j) % params_glwe->nn] += (uint64_t)u_univ->ptr[i] * m_univ_tnx->ptr[j];
			else
				um_expected_tnx->ptr[(i + j) % params_glwe->nn] -= (uint64_t)u_univ->ptr[i] * m_univ_tnx->ptr[j];
		}
	// to rnx
	pvda_tnx_to_rnx(um_expected_rnx, um_expected_tnx);

	// Generate and prepare a GLWEGadget for u
	glwegadget_secret_encrypt(module, glwegadget_ct, sk_prep, u_univ, &noise);
	glwegadget_prepare(module, glwegad_prep, glwegadget_ct);

	//Half product of GLWEGadget(u) with m
	glwegadget_half_prod(module, &glwe->v, glwegad_prep, &m->v);
	pvda_glwe_normalize(module, &glwe->v, &glwe->v);

	// Decrypt the result into um_observed, which should be u*m
	pvda_glwe_decrypt(module, &um_observed->v, sk_prep, &glwe->v);
	pvda_biv_to_rnx(module, um_observed_rnx, &um_observed->v, 0);

	//Assert that the observed and expected values for u*m are close enough
	pvda_assert_polynomial_distance(params_glwe, um_observed_rnx, um_expected_rnx, err_length, critical_err_length);

	pvda_glwe_sk_free(sk);
	pvda_glwe_sk_prep_free(sk_prep);
	pvda_glwe_free(glwe);
	delete_glwegadget(glwegadget_ct);
	delete_glwegadget_prep(glwegad_prep);
	pvda_znx_free(u_univ);
	pvda_tnx_free(m_univ_tnx);
	pvda_rnx_free(m_univ_rnx);
	pvda_tnx_free(um_expected_tnx);
	pvda_rnx_free(um_expected_rnx);
	pvda_biv_free(um_observed);
	pvda_rnx_free(um_observed_rnx);
	pvda_biv_free(m);
	DELETE_PVDA_PARAMS_GGSWGAD;
}

PVDA_TEST_P(glwegadget_half_product_dft_to_dft, without_error, PvdaTstParams, default_params_fn)
{
	INIT_PVDA_PARAMS_GGSWGAD(param);

	noise.sigma = 0;

	double biv_epsilon = pvda_test_glwe_epsilon(params_glwe);
	double err_length =
	    params_glwe->nn * (2 * DBL_EPSILON + biv_epsilon) + 2 * params_glwe->nb_limbs_mask * biv_epsilon;
	double critical_err_length =
	    params_glwe->nn * (3 * DBL_EPSILON + biv_epsilon) + 2 * params_glwe->nb_limbs_mask * biv_epsilon;

	PvdaGlweSk* sk                         = pvda_glwe_sk_new(params_glwe);
	PvdaGlweSkPrep* sk_prep                = pvda_glwe_sk_prep_new(module, params_glwe);
	PvdaGlweDft* glwe_dft                  = pvda_glwe_dft_new(module, params_glwe);
	PvdaGlwe* glwe                         = pvda_glwe_new(module, params_glwe);
	GLWEGadgetCiphertext* glwegadget_ct    = new_glwegadget(params_glwegadget);
	GLWEGadgetCiphertextPrep* glwegad_prep = new_glwegadget_prep(module, params_glwegadget);
	PvdaZnx* u_univ                        = pvda_znx_new(params_glwe->nn);
	PvdaTnx* m_univ_tnx                    = pvda_tnx_new(params_glwe->nn);
	PvdaRnx* m_univ_rnx                    = pvda_rnx_new(params_glwe->nn);
	PvdaTnx* um_expected_tnx               = pvda_tnx_new(params_glwe->nn);
	PvdaRnx* um_expected_rnx               = pvda_rnx_new(params_glwe->nn);
	PvdaBiv* um_observed                   = pvda_biv_new(module, params_glwe->nb_limbs_mask, params_glwe->log2_base);
	PvdaRnx* um_observed_rnx               = pvda_rnx_new(params_glwe->nn);
	PvdaBiv* m                             = pvda_biv_new(module, params_glwe->nb_limbs_mask, params_glwe->log2_base);
	PvdaBivDft* m_dft                      = pvda_biv_dft_new(module, params_glwe->nb_limbs_mask);

	// Generate secret key
	pvda_glwe_sk_sample_uniform(pvda_test_rng(module), sk, 3);
	pvda_glwe_sk_prepare(module, sk_prep, sk);

	//Generate the public vector m and the data that will be in the gadget u
	pvda_znx_sample_uniform_pow2(pvda_test_rng(module), u_univ, 3);
	pvda_znx_sample_uniform_pow2(pvda_test_rng(module),
	                             &(PvdaZnx){.nn = m_univ_tnx->nn, .ptr = (int64_t*)m_univ_tnx->ptr}, 62);
	pvda_tnx_to_biv(module, &m->v, m_univ_tnx, 0);

	//Compute the (negacyclic) polynomial product of u*m
	memset(um_expected_tnx->ptr, 0, um_expected_tnx->nn * sizeof(*um_expected_tnx->ptr));
	for (uint64_t i = 0; i < params_glwe->nn; ++i)
		for (uint64_t j = 0; j < params_glwe->nn; ++j)
		{
			if (i + j < params_glwe->nn)
				um_expected_tnx->ptr[(i + j) % params_glwe->nn] += (uint64_t)u_univ->ptr[i] * m_univ_tnx->ptr[j];
			else
				um_expected_tnx->ptr[(i + j) % params_glwe->nn] -= (uint64_t)u_univ->ptr[i] * m_univ_tnx->ptr[j];
		}
	// to rnx
	pvda_tnx_to_rnx(um_expected_rnx, um_expected_tnx);

	// Generate and prepare a GLWEGadget for u
	glwegadget_secret_encrypt(module, glwegadget_ct, sk_prep, u_univ, &noise);
	glwegadget_prepare(module, glwegad_prep, glwegadget_ct);

	//Prepare m to be in dft space
	pvda_biv_coef_to_dft(module, m_dft, &m->v, params_glwe->nb_limbs_mask);

	//Half product of GLWEGadget(u) with m with prepared and dft inputs
	glwegadget_half_prod_dft_to_dft(module, glwe_dft, glwegad_prep, m_dft);
	pvda_glwe_dft_to_coef(module, &glwe->v, glwe_dft);  //Return the result GLWE in DFT domain to coefficient domain
	pvda_glwe_normalize(module, &glwe->v, &glwe->v);    // And normalize it

	// Decrypt the result into um_observed, which should be u*m
	pvda_glwe_decrypt(module, &um_observed->v, sk_prep, &glwe->v);
	pvda_biv_to_rnx(module, um_observed_rnx, &um_observed->v, 0);

	//Assert that the observed and expected values for u*m are close enough
	pvda_assert_polynomial_distance(params_glwe, um_observed_rnx, um_expected_rnx, err_length, critical_err_length);

	pvda_glwe_sk_free(sk);
	pvda_glwe_sk_prep_free(sk_prep);
	pvda_glwe_free(glwe);
	pvda_glwe_dft_free(glwe_dft);
	delete_glwegadget(glwegadget_ct);
	delete_glwegadget_prep(glwegad_prep);
	pvda_znx_free(u_univ);
	pvda_tnx_free(m_univ_tnx);
	pvda_rnx_free(m_univ_rnx);
	pvda_tnx_free(um_expected_tnx);
	pvda_rnx_free(um_expected_rnx);
	pvda_biv_free(um_observed);
	pvda_rnx_free(um_observed_rnx);
	pvda_biv_free(m);
	pvda_biv_dft_free(module, m_dft);
	DELETE_PVDA_PARAMS_GGSWGAD;
}

PVDA_TEST_P(glwegadget_half_product_prepared_to_dft, without_error, PvdaTstParams, default_params_fn)
{
	INIT_PVDA_PARAMS_GGSWGAD(param);

	noise.sigma = 0;

	double biv_epsilon = pvda_test_glwe_epsilon(params_glwe);
	double err_length =
	    params_glwe->nn * (2 * DBL_EPSILON + biv_epsilon) + 2 * params_glwe->nb_limbs_mask * biv_epsilon;
	double critical_err_length =
	    params_glwe->nn * (3 * DBL_EPSILON + biv_epsilon) + 2 * params_glwe->nb_limbs_mask * biv_epsilon;

	PvdaGlweSk* sk                         = pvda_glwe_sk_new(params_glwe);
	PvdaGlweSkPrep* sk_prep                = pvda_glwe_sk_prep_new(module, params_glwe);
	PvdaGlweDft* glwe_dft                  = pvda_glwe_dft_new(module, params_glwe);
	PvdaGlwe* glwe                         = pvda_glwe_new(module, params_glwe);
	GLWEGadgetCiphertext* glwegadget_ct    = new_glwegadget(params_glwegadget);
	GLWEGadgetCiphertextPrep* glwegad_prep = new_glwegadget_prep(module, params_glwegadget);
	PvdaZnx* u_univ                        = pvda_znx_new(params_glwe->nn);
	PvdaTnx* m_univ_tnx                    = pvda_tnx_new(params_glwe->nn);
	PvdaRnx* m_univ_rnx                    = pvda_rnx_new(params_glwe->nn);
	PvdaTnx* um_expected_tnx               = pvda_tnx_new(params_glwe->nn);
	PvdaRnx* um_expected_rnx               = pvda_rnx_new(params_glwe->nn);
	PvdaBiv* um_observed                   = pvda_biv_new(module, params_glwe->nb_limbs_mask, params_glwe->log2_base);
	PvdaRnx* um_observed_rnx               = pvda_rnx_new(params_glwe->nn);
	PvdaBiv* m                             = pvda_biv_new(module, params_glwe->nb_limbs_mask, params_glwe->log2_base);
	PvdaBivPrep* m_prep                    = pvda_biv_prep_new(module, params_glwe->nb_limbs_mask);

	// Generate secret key
	pvda_glwe_sk_sample_uniform(pvda_test_rng(module), sk, 3);
	pvda_glwe_sk_prepare(module, sk_prep, sk);

	//Generate the public vector m and the data that will be in the gadget u
	pvda_znx_sample_uniform_pow2(pvda_test_rng(module), u_univ, 3);
	pvda_znx_sample_uniform_pow2(pvda_test_rng(module),
	                             &(PvdaZnx){.nn = m_univ_tnx->nn, .ptr = (int64_t*)m_univ_tnx->ptr}, 62);
	pvda_tnx_to_biv(module, &m->v, m_univ_tnx, 0);

	//Compute the (negacyclic) polynomial product of u*m
	memset(um_expected_tnx->ptr, 0, um_expected_tnx->nn * sizeof(*um_expected_tnx->ptr));
	for (uint64_t i = 0; i < params_glwe->nn; ++i)
		for (uint64_t j = 0; j < params_glwe->nn; ++j)
		{
			if (i + j < params_glwe->nn)
				um_expected_tnx->ptr[(i + j) % params_glwe->nn] += (uint64_t)u_univ->ptr[i] * m_univ_tnx->ptr[j];
			else
				um_expected_tnx->ptr[(i + j) % params_glwe->nn] -= (uint64_t)u_univ->ptr[i] * m_univ_tnx->ptr[j];
		}
	// to rnx
	pvda_tnx_to_rnx(um_expected_rnx, um_expected_tnx);

	// Generate and prepare a GLWEGadget for u
	glwegadget_secret_encrypt(module, glwegadget_ct, sk_prep, u_univ, &noise);
	glwegadget_prepare(module, glwegad_prep, glwegadget_ct);

	// Get the public vector into a "prepared" for half-product format (different from DFT!)
	pvda_biv_coef_to_prep(module, m_prep, &m->v, params_glwe->nb_limbs_mask);

	//Half product of GLWEGadget(u) with m, with prepared gadget and prepared public vector, which is different than DFT
	glwegadget_half_prod_prepared_to_dft(module, glwe_dft, glwegad_prep, m_prep);
	pvda_glwe_dft_to_coef(module, &glwe->v, glwe_dft);
	pvda_glwe_normalize(module, &glwe->v, &glwe->v);

	// Decrypt the result into um_observed, which should be u*m
	pvda_glwe_decrypt(module, &um_observed->v, sk_prep, &glwe->v);
	pvda_biv_to_rnx(module, um_observed_rnx, &um_observed->v, 0);

	//Assert that the observed and expected values for u*m are close enough
	pvda_assert_polynomial_distance(params_glwe, um_observed_rnx, um_expected_rnx, err_length, critical_err_length);

	pvda_glwe_sk_free(sk);
	pvda_glwe_sk_prep_free(sk_prep);
	pvda_glwe_free(glwe);
	pvda_glwe_dft_free(glwe_dft);
	delete_glwegadget(glwegadget_ct);
	delete_glwegadget_prep(glwegad_prep);
	pvda_znx_free(u_univ);
	pvda_tnx_free(m_univ_tnx);
	pvda_rnx_free(m_univ_rnx);
	pvda_tnx_free(um_expected_tnx);
	pvda_rnx_free(um_expected_rnx);
	pvda_biv_free(um_observed);
	pvda_rnx_free(um_observed_rnx);
	pvda_biv_free(m);
	pvda_biv_prep_free(module, m_prep);
	DELETE_PVDA_PARAMS_GGSWGAD;
}
