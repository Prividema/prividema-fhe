#include <float.h>
#include <math.h>

#include "adapter/backend_internal.h"
#include "core/ggsw/ggsw_arithmetic.h"
#include "core/glwe/glwe_arithmetic.h"
#include "core/glwe/glwe_ciphertext.h"
#include "core/glwe/glwe_key.h"
#include "ggsw_params.h"
#include "glwe_params.h"
#include "pvda/poly/biv.h"
#include "pvda/poly/sample.h"
#include "pvda/poly/univ.h"
#include "pvda_test.h"
#include "test_utils.h"

/** The test is done without error, it is a proof of concept*/
PVDA_TEST_P(ggsw_external_product, without_error, PvdaTstParams, default_params_fn)
{
	INIT_PVDA_PARAMS_GGSW(param);

	//! Variance of the error's normal distributions
	params_glwe->fast_uniform_nb_bits = 0;
	sigma                             = 0;
	double eps                        = glwe_bivariate_epsilon(params_glwe);

	// Even with sigma = 0, truncating the GGSW bodies to l_b limbs leaves a rounding noise of
	// variance eps^2/12 in every row. The external product sums it over ggsw_num_rows * nn terms,
	// each multiplied by a decomposition digit of variance 4^kappa/12.
	double sigma_ext = eps * sqrt((double)ggsw_num_rows(params_ggsw) * (double)params_glwe->nn *
	                              (ldexp(1.0, 2 * (int)params_glwe->kappa) / 12) / 12);

	double err_length          = eps + 3 * sigma_ext + 3 * DBL_EPSILON;
	double critical_err_length = eps + 5 * sigma_ext + 5 * DBL_EPSILON;

	GLWESecretKey* sk_ggsw              = new_glwe_secret_key(params_glwe);
	GLWESecretKeyPrepared* sk_glwe_prep = new_glwe_secret_key_prepared(module, params_glwe);
	GGSWCiphertext* ggsw                = new_ggsw(params_ggsw);
	GLWECiphertext* glwe_tilde          = new_glwe(params_glwe);
	GLWECiphertext* ext_prod_observed   = new_glwe(params_glwe);
	PvdaZnx* u_univ                     = pvda_znx_new(params_glwe->nn);
	PvdaBiv* m                          = pvda_biv_new(module, glwe_params_l_a(params_glwe), params_glwe->kappa);

	PvdaBiv* phase_observed       = pvda_biv_new(module, glwe_params_l_a(params_glwe), params_glwe->kappa);
	PvdaRnx* um_observed_univ_rnx = pvda_rnx_new(params_glwe->nn);
	PvdaZnxPrep* u_univ_prep      = pvda_znx_prep_new(module);
	PvdaBivDft* um_dft            = pvda_biv_dft_new(module, glwe_params_l_a(params_glwe));
	PvdaBiv* um                   = pvda_biv_new(module, glwe_params_l_a(params_glwe), params_glwe->kappa);
	PvdaRnx* um_univ_rnx          = pvda_rnx_new(params_glwe->nn);

	glwe_sk_random_uniform(module, sk_ggsw, 3);
	glwe_sk_prepare(module, sk_glwe_prep, sk_ggsw);

	// Draws uniformly both messages
	pvda_znx_sample_uniform_pow2(pvdai_backend_get_rng(module), u_univ, params_glwe->kappa);
	PvdaBivView m_head = m->v;
	m_head.nb_limbs    = 1;
	pvda_biv_sample_uniform(module, pvdai_backend_get_rng(module), &m_head);

	// Computation with function
	glwe_secret_encrypt_phase(module, glwe_tilde, sk_glwe_prep, &m->v);
	ggsw_secret_encrypt(module, ggsw, sk_glwe_prep, u_univ);

	// Computes the external product of glwe_tilde and ggsw
	// It should result in a bivGLWE(u*m) using the base-2Kappa decomposition
	ggsw_external_product_unprepared(module, ext_prod_observed, glwe_tilde, ggsw);
	glwe_normalize(module, ext_prod_observed, ext_prod_observed);
	glwe_secret_decrypt(module, &phase_observed->v, sk_glwe_prep, ext_prod_observed);
	pvda_biv_to_rnx(module, um_observed_univ_rnx, &phase_observed->v, 0);

	//Computes u*m manually
	pvda_znx_coef_to_prep(module, u_univ_prep, u_univ);
	pvdai_biv_svp(module, um_dft, ggsw_params_l_tilde_a(params_ggsw), u_univ_prep, &m->v);
	pvda_biv_dft_to_coef(module, &um->v, um_dft, glwe_params_l_a(params_glwe));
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

	delete_glwe(ext_prod_observed);
	delete_glwe(glwe_tilde);
	delete_ggsw(ggsw);

	delete_glwe_secret_key(sk_ggsw);
	delete_glwe_secret_key_prepared(sk_glwe_prep);

	DELETE_PVDA_PARAMS_GGSW;
}
