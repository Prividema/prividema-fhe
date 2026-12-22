#include <float.h>
#include <math.h>

#include "adapter/backend_internal.h"
#include "pvda/ggsw/ggsw.h"
#include "pvda/ggsw/params.h"
#include "pvda/glwe/glwe.h"
#include "pvda/glwe/params.h"
#include "pvda/glwe/sk.h"
#include "pvda/poly/biv.h"
#include "pvda/poly/sample.h"
#include "pvda/poly/univ.h"
#include "pvda_test.h"
#include "test_utils.h"

/** @brief Compares a noiseless external product with the product of the messages. */
static void check_external_product(PvdaTstParams* param)
{
	INIT_PVDA_PARAMS_GGSW(param);

	//! Variance of the error's normal distributions
	noise.sigma = 0;
	double eps  = pvda_test_glwe_epsilon(params_glwe);

	// Even with sigma = 0, truncating the GGSW bodies to l_b limbs leaves a rounding noise of
	// variance eps^2/12 in every row. The external product sums it over in.nb_limbs * nn terms,
	// each multiplied by a decomposition digit of variance 4^kappa/12.
	double sigma_ext = eps * sqrt((double)params_ggsw->in.nb_limbs * (double)params_glwe->nn *
	                              (ldexp(1.0, 2 * (int)params_glwe->log2_base) / 12) / 12);

	double err_length          = eps + 3 * sigma_ext + 3 * DBL_EPSILON;
	double critical_err_length = eps + 5 * sigma_ext + 5 * DBL_EPSILON;

	PvdaGlweSk* sk_ggsw          = pvda_glwe_sk_new(params_glwe);
	PvdaGlweSkPrep* sk_glwe_prep = pvda_glwe_sk_prep_new(module, params_glwe);
	PvdaGgsw* ggsw               = pvda_ggsw_new(module, params_ggsw);
	PvdaGgswPrep* ggsw_prep      = pvda_ggsw_prep_new(module, params_ggsw);
	PvdaGlwe* glwe_tilde         = pvda_glwe_new(module, params_glwe);
	PvdaGlwe* ext_prod_observed  = pvda_glwe_new(module, params_glwe);
	PvdaZnx* u_univ              = pvda_znx_new(params_glwe->nn);
	PvdaBiv* m                   = pvda_biv_new(module, params_glwe->nb_limbs_mask, params_glwe->log2_base);

	PvdaBiv* phase_observed       = pvda_biv_new(module, params_glwe->nb_limbs_mask, params_glwe->log2_base);
	PvdaRnx* um_observed_univ_rnx = pvda_rnx_new(params_glwe->nn);
	PvdaZnxPrep* u_univ_prep      = pvda_znx_prep_new(module);
	PvdaBivDft* um_dft            = pvda_biv_dft_new(module, params_glwe->nb_limbs_mask);
	PvdaBiv* um                   = pvda_biv_new(module, params_glwe->nb_limbs_mask, params_glwe->log2_base);
	PvdaRnx* um_univ_rnx          = pvda_rnx_new(params_glwe->nn);

	pvda_glwe_sk_sample_uniform(pvda_test_rng(), sk_ggsw, 3);
	pvda_glwe_sk_prepare(module, sk_glwe_prep, sk_ggsw);

	// Draws uniformly both messages
	pvda_znx_sample_uniform_pow2(pvda_test_rng(), u_univ, params_glwe->log2_base);
	PvdaBivView m_head = m->v;
	m_head.nb_limbs    = 1;
	pvda_biv_sample_uniform(module, pvda_test_rng(), &m_head);

	// Computation with function
	pvda_glwe_encrypt(module, pvda_test_rng(), &glwe_tilde->v, sk_glwe_prep, &m->v, &pvda_test_no_noise);
	PVDA_ASSERT(PVDA_EQ(int, pvda_ggsw_encrypt(module, pvda_test_rng(), ggsw, sk_glwe_prep, u_univ, &noise), 0));
	PVDA_ASSERT(PVDA_EQ(int, pvda_ggsw_prepare(module, ggsw_prep, ggsw), 0));

	// Computes the external product of glwe_tilde and ggsw
	// It should result in a bivGLWE(u*m) using the base-2Kappa decomposition
	PVDA_ASSERT(PVDA_EQ(int, pvda_glwe_external_product(module, &ext_prod_observed->v, &glwe_tilde->v, ggsw_prep), 0));
	pvda_glwe_normalize(module, &ext_prod_observed->v, &ext_prod_observed->v);
	pvda_glwe_decrypt(module, &phase_observed->v, sk_glwe_prep, &ext_prod_observed->v);
	pvda_biv_to_rnx(module, um_observed_univ_rnx, &phase_observed->v, 0);

	//Computes u*m manually
	pvda_znx_coef_to_prep(module, u_univ_prep, u_univ);
	pvdai_biv_svp(module, um_dft, params_ggsw->in.nb_limbs_mask, u_univ_prep, &m->v);
	pvda_biv_dft_to_coef(module, &um->v, um_dft, params_glwe->nb_limbs_mask);
	pvda_biv_normalize(module, &um->v, &um->v);
	pvda_biv_to_rnx(module, um_univ_rnx, &um->v, 0);

	//! Asserts um_computed_univ(X) = u * m_univ
	pvda_assert_polynomial_distance(params_glwe, um_observed_univ_rnx, um_univ_rnx, err_length, critical_err_length);

	// Clean up
	pvda_biv_free(m);
	pvda_znx_free(u_univ);
	pvda_znx_prep_free(module, u_univ_prep);
	pvda_biv_free(phase_observed);
	pvda_biv_free(um);
	pvda_rnx_free(um_univ_rnx);
	pvda_biv_dft_free(module, um_dft);
	pvda_rnx_free(um_observed_univ_rnx);

	pvda_glwe_free(ext_prod_observed);
	pvda_glwe_free(glwe_tilde);
	pvda_ggsw_free(ggsw);
	pvda_ggsw_prep_free(ggsw_prep);

	pvda_glwe_sk_free(sk_ggsw);
	pvda_glwe_sk_prep_free(sk_glwe_prep);

	DELETE_PVDA_PARAMS_GGSW;
}

PVDA_TEST_P(ggsw_external_product, without_error, PvdaTstParams, default_params_fn) { check_external_product(param); }

PVDA_TEST_P(ggsw_external_product, full_scale, PvdaTstParams, full_scale_params_fn) { check_external_product(param); }
