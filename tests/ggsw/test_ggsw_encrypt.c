#include <float.h>
#include <math.h>

#include "adapter/backend_internal.h"
#include "core/ggsw/ggsw_arithmetic.h"
#include "core/glwe/glwe_arithmetic.h"
#include "ggsw_ciphertext.h"
#include "ggsw_utils.h"
#include "glwe_ciphertext.h"
#include "glwe_key.h"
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
	double biv_epsilon         = glwe_bivariate_epsilon(params_glwe);
	double tst_epsilon         = DBL_EPSILON;
	double max_err_length      = 3 * sigma + tst_epsilon + 2 * biv_epsilon;
	double critical_err_length = 5 * sigma + tst_epsilon + 2 * biv_epsilon;

	GLWESecretKey* sk              = new_glwe_secret_key(params_glwe);
	GLWESecretKeyPrepared* sk_prep = new_glwe_secret_key_prepared(module, params_glwe);
	GGSWCiphertext* ggsw           = new_ggsw(params_ggsw);
	PvdaZnx* m_univ                = pvda_znx_new(params_glwe->nn);
	// Variables to compute the phase of each ggsw's row

	// Draws uniformly in (Zn[X])^k the secret key
	glwe_sk_random_uniform(module, sk, 3);
	glwe_sk_prepare(module, sk_prep, sk);
	pvda_znx_sample_uniform_pow2(pvdai_backend_get_rng(module), m_univ, params_glwe->kappa);

	ggsw_secret_encrypt(module, ggsw, sk_prep, m_univ);

	check_ggsw(module, ggsw, sk_prep, m_univ, max_err_length, critical_err_length);

	// Clean up
	pvda_znx_free(m_univ);
	delete_ggsw(ggsw);
	delete_glwe_secret_key_prepared(sk_prep);
	delete_glwe_secret_key(sk);

	DELETE_PVDA_PARAMS_GGSW;
}
