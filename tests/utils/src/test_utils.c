
#include "test_utils.h"

#include <math.h>
#include <stdint.h>
#include <stdlib.h>

#include "backend_internal.h"
#include "common/error_internal.h"
#include "common/math_internal.h"
#include "glwe_params.h"
#include "pvda_test.h"
#include "random_polynomial.h"
#include "rng.h"
#include "univariate_polynomial.h"

double generate_sigma(PvdaTstParams* p)
{
	if (p->sigma > 0.0) return p->sigma;
	if (p->sigma < 0.0) return ldexp(1.0, (int)p->sigma);

	// If p == 0 default sigma which has arbitrarily chosen to be 4 bits of the last limb: 2^(4-K*l_a)
	int64_t l_a = ((p->ciphertext_nb_limbs + 1) / (p->k + 1));
	return ldexp(1.0, 4 - l_a * p->kappa);
}

void pvda_assert_polynomial_distance(const GLWEParams* params_glwe, PolyUnivRnX* a, PolyUnivRnX* b, double max_err,
                                     double critical_err)
{
	const int prob_factor = 3;

	int big_error_count = 0;
	for (uint64_t p = 0; p < params_glwe->nn; p++)
	{
		double diff = pvdai_rnx_get_torus_distance(a[p], b[p]);

		PVDA_ASSERT_MSG(PVDA_LT(dbl, diff, critical_err), "Difference outside range (too big)");

		int cond = diff < max_err;

		if (!cond) big_error_count++;
	}

	int max_fails = (int)(prob_factor * 0.0027 * (double)params_glwe->nn);
	PVDA_ASSERT_MSG(big_error_count <= max_fails, "Too many values not following the dist");
}

void assert_tnx_close_enough(uint64_t a, uint64_t b, uint64_t bits)
{
	uint64_t diff = pvdai_tnx_get_torus_distance(a, b);
	if (bits >= 64)
	{
		uint64_t max_diff = 1;
		PVDA_ASSERT(PVDA_LE(u64, diff, max_diff));
	}
	else
	{
		uint64_t max_diff = 1ULL << (64 - bits);
		PVDA_ASSERT(PVDA_LT(u64, diff, max_diff));
	}
}
void assert_tnx_close_enough_vec(uint64_t* a, uint64_t* b, uint64_t n, uint64_t bits)
{
	for (uint64_t i = 0; i < n; ++i) assert_tnx_close_enough(a[i], b[i], bits);
}

PvdaTestParamTable default_params_fn(void)
{
	static PvdaTstParams default_params[] = {
	    {.nn                        = 1024,
		 .k                         = 1,
		 .kappa                     = 4,
		 .ciphertext_nb_limbs       = 8l * 2,
		 .ciphertext_nb_limbs_tilde = 8l * 2,
		 .sigma                     = 0},  // toy params, let default sigma
	    {.nn                        = (1 << 14),
		 .k                         = 1,
		 .kappa                     = 19,
		 .ciphertext_nb_limbs       = 15l * 2,
		 .ciphertext_nb_limbs_tilde = 15l * 2,
		 .sigma                     = 0},  // lattigo params, default sigma
	    {.nn                        = 1024,
		 .k                         = 4,
		 .kappa                     = 8,
		 .ciphertext_nb_limbs       = 9l * 5,
		 .ciphertext_nb_limbs_tilde = 9l * 5,
		 .sigma                     = 0},  // k > 1 params
	    {.nn                        = 1024,
		 .k                         = 4,
		 .kappa                     = 8,
		 .ciphertext_nb_limbs       = 9l * 5 - 1,
		 .ciphertext_nb_limbs_tilde = 9l * 5 - 1,
		 .sigma                     = 0},  // k > 1 l_a != l_b params
	    {.nn                        = 1024,
		 .k                         = 4,
		 .kappa                     = 8,
		 .ciphertext_nb_limbs       = 9l * 5 - 1,
		 .ciphertext_nb_limbs_tilde = 9l * 5,
		 .sigma                     = 0},  // k > 1 l_a != l_b params
	};

	return PVDA_TEST_PARAMS(default_params);
}

int rnx_random_vec(const PvdaBackend* module, PolyUnivRnX* res, GLWEParams* params_glwe)
{
	int status = -1;

	PolyUnivTnX* tmp_tnx = new_univ_tnx(params_glwe);

	// (ab)use the fact that tnx and Z mod 2^64 are isomorphic and
	// the memory representation is the same for isomorphic values
	univ_znx_random_uniform_pow2(module, (int64_t*)tmp_tnx, params_glwe->nn, 64);

	univ_tnx_to_rnx(params_glwe, res, tmp_tnx);

	status = 0;
	delete_univ_tnx(tmp_tnx);
	return status;
}
/*

OLD CODE that might be useful later on

void printf_glwe(GLWECiphertext* glwe)
{
    for (int64_t j = 0; j < KBASE + 1; j++) printf_poly_biv(glwe->vec + j * NBASE, (KBASE + 1) * NBASE, NBASE, LBASE);
}

void printf_glwe_dft(MODULE* module, GLWECiphertextDFT* glwe_dft)
{
    int64_t* glwe_vec = malloc(glwe_params_bytes(glwe_dft->params));
    pvda_vec_znx_idft(module, glwe_vec, glwe_params_n_limbs(glwe_dft->params), glwe_dft->vec,
                      glwe_params_n_limbs(glwe_dft->params));

    for (int64_t j = 0; j < KBASE + 1; j++) printf_poly_biv(glwe_vec + j * NBASE, (KBASE + 1) * NBASE, NBASE, LBASE);

    free(glwe_vec);
}

*/

/** @brief (a + b) mod m for a, b < m, without overflow. */
static uint64_t test_addmod(uint64_t a, uint64_t b, uint64_t m) { return a >= m - b ? a - (m - b) : a + b; }

uint64_t pvda_test_mulmod(uint64_t a, uint64_t b, uint64_t m)
{
	uint64_t r = 0;
	a %= m;
	while (b)
	{
		if (b & 1) r = test_addmod(r, a, m);
		a = test_addmod(a, a, m);
		b >>= 1;
	}
	return r;
}

PvdaBackend* pvda_test_backend(uint64_t nn)
{
	PvdaBackend* module = pvda_new_spqlios_backend(nn);
	if (!module) return NULL;
	PvdaSeed seed;
	pvda_test_rand_bytes(seed.bytes, PVDA_SEED_BYTES);
	if (pvda_backend_set_rng(module, pvda_rng_get_type(pvdai_backend_get_rng(module)), &seed) != 0)
	{
		pvda_delete_backend(module);
		return NULL;
	}
	return module;
}
