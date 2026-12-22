
#include <inttypes.h>
#include <stdint.h>

#include "adapter/backend_internal.h"
#include "common/log_internal.h"
#include "pvda/common/status.h"
#include "pvda/glwe/sk.h"
#include "pvda/poly/biv.h"
#include "pvda_test.h"
#include "test_utils.h"

//! bivGLWE KEY PART (begin)

/**
 * @brief Ensures pvda_glwe_sk_new returns a non-NULL pointer when values != NULL.
 */
PVDA_TEST_P(pvda_glwe_sk_new, values_not_null, PvdaTstParams, default_params_fn)
{
	INIT_PVDA_PARAMS_GLWE(param);

	PvdaGlweSk* sk = pvda_glwe_sk_new(params_glwe);

	PVDA_ASSERT_MSG(PVDA_EQ(int, sk != NULL, 1), "pvda_glwe_sk_new failed.");

	pvda_glwe_sk_free(sk);

	DELETE_PVDA_PARAMS_GLWE;
}

/**
 * @brief Ensures glwe_sk_random_uniform returns a non-NULL pointer when values != NULL.
 */
PVDA_TEST_P(glwe_sk_random_uniform, values_not_null, PvdaTstParams, default_params_fn)
{
	INIT_PVDA_PARAMS_GLWE(param);

	// Create a bivGLWE secret key
	PvdaGlweSk* sk = pvda_glwe_sk_new(params_glwe);

	// Draw uniformly in Zn[X] the bivGLWE secret key's values
	int status = pvda_glwe_sk_sample_uniform(pvda_test_rng(module), sk, 2);

	// Asserts glwe_sk_random_uniform worked
	PVDA_ASSERT_MSG(PVDA_EQ(int, status, 0), "glwe_sk_random_uniform failed.");

	pvda_glwe_sk_free(sk);

	DELETE_PVDA_PARAMS_GLWE;
}

/**
 * @brief Ensures glwe_sk_random_uniform's coefficients are in the provided bounds
 */
PVDA_TEST_P(glwe_sk_random_uniform, values_bounds, PvdaTstParams, default_params_fn)
{
	INIT_PVDA_PARAMS_GLWE(param);

	// Create a bivGLWE secret key
	PvdaGlweSk* sk = pvda_glwe_sk_new(params_glwe);

	int bitsp[] = {1, 2, 3, 4, 5, 6, 7, 11, 13, 32, 33};

	for (size_t b = 0; b < sizeof(bitsp) / sizeof(bitsp[0]); ++b)
	{
		int nb_bits = bitsp[b];
		int status  = pvda_glwe_sk_sample_uniform(pvda_test_rng(module), sk, nb_bits);

		int64_t lb = -(INT64_C(1) << (nb_bits - 1));
		int64_t ub = -lb - 1;

		PVDA_ASSERT_MSG(PVDA_EQ(int, status, 0), "glwe_sk_random_uniform failed.");

		for (uint64_t i = 0; i < params_glwe->nn * params_glwe->k; ++i)
		{
			PVDA_ASSERT_MSG(sk->coefs[i] >= lb && sk->coefs[i] <= ub,
			                "%d bits: value %" PRId64 " out of [%" PRId64 ", %" PRId64 "]", nb_bits, sk->coefs[i], lb,
			                ub);
		}
	}

	pvda_glwe_sk_free(sk);

	DELETE_PVDA_PARAMS_GLWE;
}

/**
 * @brief Ensures glwe_sk_random_binary returns a non-NULL pointer when values != NULL.
 */
PVDA_TEST_P(glwe_sk_random_binary, values_not_null, PvdaTstParams, default_params_fn)
{
	INIT_PVDA_PARAMS_GLWE(param);

	// Create a bivGLWE secret key
	PvdaGlweSk* sk = pvda_glwe_sk_new(params_glwe);

	// Draw uniformly in Zn[X] the bivGLWE secret key's values
	int status = pvda_glwe_sk_sample_binary(pvda_test_rng(module), sk);

	PVDA_ASSERT_MSG(PVDA_EQ(int, status, 0), "glwe_sk_random_binary failed.");

	pvda_glwe_sk_free(sk);

	DELETE_PVDA_PARAMS_GLWE;
}

/**
 * @brief Ensures glwe_sk_random_binary's generated key is actually binary
 */
PVDA_TEST_P(glwe_sk_random_binary, values_binary, PvdaTstParams, default_params_fn)
{
	INIT_PVDA_PARAMS_GLWE(param);

	// Create a bivGLWE secret key
	PvdaGlweSk* sk = pvda_glwe_sk_new(params_glwe);

	int status = pvda_glwe_sk_sample_binary(pvda_test_rng(module), sk);

	PVDA_ASSERT_MSG(PVDA_EQ(int, status, 0), "glwe_sk_random_binary failed.");

	for (uint64_t i = 0; i < params_glwe->nn * params_glwe->k; ++i)
	{
		PVDA_ASSERT_MSG(sk->coefs[i] == 0 || sk->coefs[i] == 1, "Non-binary values");
	}

	pvda_glwe_sk_free(sk);

	DELETE_PVDA_PARAMS_GLWE;
}

/**
 * @brief Ensures glwe_sk_random_binary returns a non-NULL pointer when values != NULL.
 */
PVDA_TEST_P(glwe_sk_random_ternary, values_not_null, PvdaTstParams, default_params_fn)
{
	INIT_PVDA_PARAMS_GLWE(param);

	// Create a bivGLWE secret key
	PvdaGlweSk* sk = pvda_glwe_sk_new(params_glwe);

	// Draw uniformly in Zn[X] the bivGLWE secret key's values
	int status = pvda_glwe_sk_sample_ternary(pvda_test_rng(module), sk);

	// Asserts glwe_sk_random_uniform worked
	PVDA_ASSERT_MSG(PVDA_EQ(int, status, 0), "glwe_sk_random_ternary failed.");

	pvda_glwe_sk_free(sk);

	DELETE_PVDA_PARAMS_GLWE;
}

/**
 * @brief Ensures glwe_sk_random_binary's generated key is actually binary
 */
PVDA_TEST_P(glwe_sk_random_ternary, values_ternary, PvdaTstParams, default_params_fn)
{
	INIT_PVDA_PARAMS_GLWE(param);

	// Create a bivGLWE secret key
	PvdaGlweSk* sk = pvda_glwe_sk_new(params_glwe);

	int status = pvda_glwe_sk_sample_ternary(pvda_test_rng(module), sk);

	PVDA_ASSERT_MSG(PVDA_EQ(int, status, 0), "glwe_sk_random_ternary failed.");

	for (uint64_t i = 0; i < params_glwe->nn * params_glwe->k; ++i)
	{
		PVDA_ASSERT_MSG(sk->coefs[i] == 0 || sk->coefs[i] == 1 || sk->coefs[i] == -1, "Non-binary values");
	}

	pvda_glwe_sk_free(sk);

	DELETE_PVDA_PARAMS_GLWE;
}

// =============================================
// |                                           |
// |     Extraction, preparation, edge cases   |
// |                                           |
// =============================================

#define KN 64
#define KK 3

static PvdaGlweParams key_params(void) { return pvda_test_glwe_params(KN, KK, 10, 4 * KK + 4); }

PVDA_TEST(glwe_key, new_key_is_zero_and_sized_by_the_parameters)
{
	const PvdaGlweParams params_val   = key_params();
	const PvdaGlweParams* params_glwe = &params_val;
	PvdaGlweSk* sk                    = pvda_glwe_sk_new(params_glwe);
	PVDA_ASSERT(PVDA_EQ(u64, sk->nn, KN));
	PVDA_ASSERT(PVDA_EQ(u64, sk->k, KK));
	for (int i = 0; i < KN * KK; ++i) PVDA_ASSERT(PVDA_EQ(i64, sk->coefs[i], 0));
	pvda_glwe_sk_free(sk);
	pvda_glwe_sk_free(NULL);
}

PVDA_TEST(glwe_key, extract_poly_views_the_key)
{
	const PvdaGlweParams params_val   = key_params();
	const PvdaGlweParams* params_glwe = &params_val;
	PvdaGlweSk* sk                    = pvda_glwe_sk_new(params_glwe);
	for (int i = 0; i < KN * KK; ++i) sk->coefs[i] = i;
	for (uint64_t j = 0; j < KK; ++j)
	{
		PvdaZnx s_j = pvda_glwe_sk_get_poly(sk, j);
		PVDA_ASSERT(PVDA_EQ(ptr, s_j.ptr, sk->coefs + j * KN));
		PVDA_ASSERT(PVDA_EQ(u64, s_j.nn, KN));
		PVDA_ASSERT(PVDA_EQ(i64, s_j.ptr[0], (int64_t)(j * KN)));
	}
	// A view: writing through it modifies the key
	pvda_glwe_sk_get_poly(sk, KK - 1).ptr[KN - 1] = -5;
	PVDA_ASSERT(PVDA_EQ(i64, sk->coefs[KN * KK - 1], -5));
	pvda_glwe_sk_free(sk);
}

PVDA_TEST(glwe_key, uniform_key_bounds_and_invalid_bits)
{
	const PvdaGlweParams params_val   = key_params();
	const PvdaGlweParams* params_glwe = &params_val;
	PvdaBackend* module               = pvda_test_backend(KN);
	PvdaGlweSk* sk                    = pvda_glwe_sk_new(params_glwe);
	PVDA_ASSERT(PVDA_EQ(int, pvda_glwe_sk_sample_uniform(pvda_test_rng(module), sk, 1), 0));  // {-1, 0}
	for (int i = 0; i < KN * KK; ++i) PVDA_ASSERT(sk->coefs[i] == 0 || sk->coefs[i] == -1);
	PVDA_ASSERT(PVDA_EQ(int, pvda_glwe_sk_sample_uniform(pvda_test_rng(module), sk, 64), 0));
	PVDA_ASSERT(PVDA_EQ(int, pvda_glwe_sk_sample_uniform(pvda_test_rng(module), sk, 0), PVDA_STATUS_INVALID_ARGUMENT));
	PVDA_ASSERT(PVDA_EQ(int, pvda_glwe_sk_sample_uniform(pvda_test_rng(module), sk, 65), PVDA_STATUS_INVALID_ARGUMENT));
	pvda_glwe_sk_free(sk);
	pvda_backend_free(module);
}

PVDA_TEST(glwe_key, sampling_is_sized_by_the_key)
{
	// A key smaller than the ring of the module: only its own k * nn coefficients are written
	PvdaGlweParams params_glwe_val    = pvda_test_glwe_params(16, 1, 10, 4);
	const PvdaGlweParams* params_glwe = &params_glwe_val;
	PvdaBackend* module               = pvda_test_backend(1024);
	PvdaGlweSk* sk                    = pvda_glwe_sk_new(params_glwe);
	PVDA_ASSERT(PVDA_EQ(int, pvda_glwe_sk_sample_ternary(pvda_test_rng(module), sk), 0));
	PVDA_ASSERT(PVDA_EQ(int, pvda_glwe_sk_sample_binary(pvda_test_rng(module), sk), 0));
	PVDA_ASSERT(PVDA_EQ(int, pvda_glwe_sk_sample_uniform(pvda_test_rng(module), sk, 3), 0));
	pvda_glwe_sk_free(sk);
	pvda_backend_free(module);
}

PVDA_TEST(glwe_key, prepare_copies_coefficients_and_prepares_each_component)
{
	const PvdaGlweParams params_val   = key_params();
	const PvdaGlweParams* params_glwe = &params_val;
	PvdaBackend* module               = pvda_test_backend(KN);
	PvdaGlweSk* sk                    = pvda_glwe_sk_new(params_glwe);
	PvdaGlweSkPrep* sk_prep           = pvda_glwe_sk_prep_new(module, params_glwe);
	PVDA_ASSERT((sk_prep) != NULL);
	PVDA_ASSERT(PVDA_EQ(ptr, (const void*)sk_prep->backend, (const void*)module));
	PVDA_ASSERT(PVDA_EQ(u64, sk_prep->nn, KN));
	PVDA_ASSERT(PVDA_EQ(u64, sk_prep->k, KK));

	PVDA_ASSERT(PVDA_EQ(int, pvda_glwe_sk_sample_ternary(pvda_test_rng(module), sk), 0));
	PVDA_ASSERT(PVDA_EQ(int, pvda_glwe_sk_prepare(module, sk_prep, sk), 0));

	int64_t one[KN]     = {1}, got[KN];  // the constant polynomial 1
	PvdaBivView one_biv = {
	    .backend = module, .nn = KN, .nb_limbs = 1, .log2_base = params_glwe->log2_base, .stride = KN, .ptr = one};
	PvdaBivView got_biv = {
	    .backend = module, .nn = KN, .nb_limbs = 1, .log2_base = params_glwe->log2_base, .stride = KN, .ptr = got};
	PvdaBivDft* dft = pvdai_biv_dft_new(module, 1);
	for (uint64_t j = 0; j < KK; ++j)
	{
		// Coefficient copy, as a view into the prepared key
		PvdaZnx c = pvda_glwe_sk_prep_get_coef(sk_prep, j);
		PVDA_ASSERT(PVDA_EQ(ptr, c.ptr, sk_prep->coefs + j * KN));
		for (int p = 0; p < KN; ++p) PVDA_ASSERT(PVDA_EQ(i64, c.ptr[p], sk->coefs[j * KN + p]));

		// Prepared component j: s_j * 1 = s_j
		const PvdaZnxPrep* s_j = pvda_glwe_sk_prep_get_poly(sk_prep, j);
		PVDA_ASSERT((s_j) != NULL);
		PVDA_ASSERT(PVDA_EQ(int, pvdai_biv_svp(module, dft, 1, s_j, &one_biv), 0));
		PVDA_ASSERT(PVDA_EQ(int, pvdai_biv_dft_to_coef(module, &got_biv, dft, 1, NULL), 0));
		for (int p = 0; p < KN; ++p)
			PVDA_ASSERT_MSG(PVDA_EQ(i64, got[p], sk->coefs[j * KN + p]), "component %" PRIu64 " coef %d", j, p);
	}

	pvdai_biv_dft_free(module, dft);
	pvda_glwe_sk_prep_free(sk_prep);
	pvda_glwe_sk_prep_free(NULL);
	pvda_glwe_sk_free(sk);
	pvda_backend_free(module);
}
