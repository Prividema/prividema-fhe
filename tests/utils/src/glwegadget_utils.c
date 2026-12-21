#include "glwegadget_utils.h"

#include <math.h>
#include <stdint.h>
#include <stdlib.h>
#include <string.h>

#include "glwe_ciphertext.h"
#include "pvda/poly/biv.h"
#include "pvda/poly/univ.h"
#include "pvda_test.h"
#include "test_utils.h"

void check_glwegadget(const PvdaBackend* module, const GLWEGadgetCiphertext* glwegadget_ct,
                      const GLWESecretKeyPrepared* sk_prep, const PvdaZnx* expected, double max_err,
                      double critical_err)
{
	const GLWEGadgetParams* params_glwegadget = glwegadget_ct->params;
	const GLWEParams* params_glwe             = params_glwegadget->params_glwe;
	PvdaBiv* phase_computed                   = pvda_biv_new(module, glwe_params_l_a(params_glwe), params_glwe->kappa);
	PvdaRnx* phase_observed_univ_rnx          = pvda_rnx_new(params_glwe->nn);
	PvdaRnx* phase_expected_univ_rnx          = pvda_rnx_new(params_glwe->nn);

	for (uint64_t prec_lvl = 1; prec_lvl < params_glwegadget->l_tilde; ++prec_lvl)
	{
		PVDA_ASSERT(pvda_biv_zero(module, &phase_computed->v) == 0);
		pvda_rnx_zero(phase_observed_univ_rnx);
		pvda_rnx_zero(phase_expected_univ_rnx);

		GLWECiphertext glwe_ct = glwegadget_glwe_view(glwegadget_ct, prec_lvl);
		int code               = glwe_secret_decrypt(module, &phase_computed->v, sk_prep, &glwe_ct);
		PVDA_ASSERT(code == 0);
		pvda_biv_to_rnx(module, phase_observed_univ_rnx, &phase_computed->v, 0);

		for (uint64_t p = 0; p < params_glwe->nn; p++)
			phase_expected_univ_rnx->ptr[p] =
			    ldexp((double)expected->ptr[p], -(params_glwegadget->kappa_tilde * prec_lvl));

		pvda_assert_polynomial_distance(params_glwe, phase_observed_univ_rnx, phase_expected_univ_rnx, max_err,
		                                critical_err);
	}

	pvda_biv_free(phase_computed);
	pvda_rnx_free(phase_expected_univ_rnx);
	pvda_rnx_free(phase_observed_univ_rnx);
}

int64_t info_bits_half_prod(const GLWEParams* params_glwe, const GLWEGadgetParams* params_glwegadget)
{
	int decomp_info_bits = params_glwe->kappa * glwe_params_l_b(params_glwe);

	int log2n   = ceil(log2(params_glwe->nn));
	int log2nlt = ceil(log2(params_glwe->nn * params_glwegadget->l_tilde));

	decomp_info_bits -= log2n;
	decomp_info_bits -= log2nlt;
	decomp_info_bits -= 2;

	return decomp_info_bits;
}
