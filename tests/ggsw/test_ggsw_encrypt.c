#include <float.h>
#include <math.h>

#include "adapter/backend_internal.h"
#include "ggsw_utils.h"
#include "pvda/ggsw/ggsw.h"
#include "pvda/glwe/dft.h"
#include "pvda/glwe/glwe.h"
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
PVDA_TEST_P(ggsw_secret_encrypt, works, PvdaTstParams, default_params_fn)
{
	INIT_PVDA_PARAMS_GGSW(param);

	//Acceptable error:
	// 3/5 sigma from the Normal error we add for encryption
	// N * DBL_EPSILON from N-len polynomial multiplication
	// 2 * biv_epsilon for bivariate to/from conversion
	double biv_epsilon         = pvda_test_glwe_epsilon(params_glwe);
	double tst_epsilon         = DBL_EPSILON;
	double max_err_length      = 3 * noise.sigma + tst_epsilon + 2 * biv_epsilon;
	double critical_err_length = 5 * noise.sigma + tst_epsilon + 2 * biv_epsilon;

	PvdaGlweSk* sk          = pvda_glwe_sk_new(params_glwe);
	PvdaGlweSkPrep* sk_prep = pvda_glwe_sk_prep_new(module, params_glwe);
	PvdaGgsw* ggsw          = pvda_ggsw_new(module, params_ggsw);
	PvdaZnx* m_univ         = pvda_znx_new(params_glwe->nn);
	// Variables to compute the phase of each ggsw's row

	// Draws uniformly in (Zn[X])^k the secret key
	pvda_glwe_sk_sample_uniform(pvda_test_rng(module), sk, 3);
	pvda_glwe_sk_prepare(module, sk_prep, sk);
	pvda_znx_sample_uniform_pow2(pvda_test_rng(module), m_univ, params_glwe->log2_base);

	PVDA_ASSERT(PVDA_EQ(int, pvda_ggsw_encrypt(module, pvda_test_rng(module), ggsw, sk_prep, m_univ, &noise), 0));

	check_ggsw(module, ggsw, sk_prep, m_univ, max_err_length, critical_err_length);

	// Clean up
	pvda_znx_free(m_univ);
	pvda_ggsw_free(ggsw);
	pvda_glwe_sk_prep_free(sk_prep);
	pvda_glwe_sk_free(sk);

	DELETE_PVDA_PARAMS_GGSW;
}
