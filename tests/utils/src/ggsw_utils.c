
#include <math.h>
#include <stdint.h>
#include <string.h>

#include "adapter/backend_internal.h"
#include "ggsw_ciphertext.h"
#include "ggsw_params.h"
#include "glwe_ciphertext.h"
#include "glwe_params.h"
#include "pvda/poly/biv.h"
#include "pvda/poly/univ.h"
#include "pvda_test.h"
#include "test_utils.h"

void check_ggsw(const PvdaBackend* module, const GGSWCiphertext* ggsw, const GLWESecretKeyPrepared* sk_prep,
                const PvdaZnx* expected, double max_err, double critical_err)
{
	const GGSWParams* params_ggsw    = ggsw->params;
	const GLWEParams* params_glwe    = params_ggsw->params_glwe;
	uint64_t nn                      = params_glwe->nn;
	PvdaBiv* phase_computed          = pvda_biv_new(module, glwe_params_l_a(params_glwe), params_glwe->kappa);
	PvdaRnx* phase_observed_univ_rnx = pvda_rnx_new(params_glwe->nn);
	PvdaRnx* phase_expected_univ_rnx = pvda_rnx_new(params_glwe->nn);
	PvdaZnxDft* m_skj_univ_dft       = pvda_znx_dft_new(module);
	PvdaZnxDft* m_univ_dft           = pvda_znx_dft_new(module);
	PvdaZnx* m_skj_univ              = pvda_znx_new(params_glwe->nn);

	pvda_znx_coef_to_dft(module, m_univ_dft, expected);

	for (uint64_t ij = 0; ij < ggsw_num_rows(params_ggsw); ++ij)
	{
		uint64_t sk_idx   = (ij % (params_ggsw->k_tilde + 1));
		uint64_t prec_lvl = ij / (params_ggsw->k_tilde + 1) + 1;
		PVDA_ASSERT(pvda_biv_zero(module, &phase_computed->v) == 0);
		pvda_rnx_zero(phase_observed_univ_rnx);
		pvda_znx_zero(m_skj_univ);
		pvda_rnx_zero(phase_expected_univ_rnx);

		// Retrieves the phase, which should equal -m * sk_j / 2^{kappa_tilde * i}) + err
		GLWECiphertext glwe_ct = ggsw_glwe_view(ggsw, sk_idx, prec_lvl);
		int code               = glwe_secret_decrypt(module, &phase_computed->v, sk_prep, &glwe_ct);
		PVDA_ASSERT(code == 0);
		pvda_biv_to_rnx(module, phase_observed_univ_rnx, &phase_computed->v, 0);

		// Computes -m * sk_j / 2^{i*kappa_tilde}
		if (sk_idx < params_ggsw->k_tilde)
		{
			PVDA_ASSERT(pvdai_biv_dft_svp(module, pvdai_znx_dft_view(module, m_skj_univ_dft), 1,
			                              glwe_prepared_sk_extract_poly_prep(sk_prep, sk_idx),
			                              pvdai_znx_dft_view_const(module, m_univ_dft), 1) == 0);

			PVDA_ASSERT(pvda_znx_dft_to_coef(module, m_skj_univ, m_skj_univ_dft) == 0);
			for (uint64_t p = 0; p < nn; ++p) m_skj_univ->ptr[p] = -m_skj_univ->ptr[p];
		}

		for (uint64_t p = 0; p < params_glwe->nn; p++)
			phase_expected_univ_rnx->ptr[p] =
			    ldexp((sk_idx == params_ggsw->k_tilde) ? (double)expected->ptr[p] : (double)m_skj_univ->ptr[p],
				      -(params_ggsw->kappa_tilde * prec_lvl));

		pvda_assert_polynomial_distance(params_glwe, phase_observed_univ_rnx, phase_expected_univ_rnx, max_err,
		                                critical_err);
	}

	pvda_biv_free(phase_computed);
	pvda_rnx_free(phase_observed_univ_rnx);
	pvda_rnx_free(phase_expected_univ_rnx);
	pvda_znx_dft_free(module, m_skj_univ_dft);
	pvda_znx_dft_free(module, m_univ_dft);
	pvda_znx_free(m_skj_univ);
}
