
#include <inttypes.h>
#include <stdint.h>

#include "adapter/backend_internal.h"
#include "common/log_internal.h"
#include "core/glwe/glwe_key.h"
#include "pvda/poly/biv.h"
#include "pvda_test.h"
#include "test_utils.h"

//! bivGLWE KEY PART (begin)

/**
 * @brief Ensures new_glwe_secret_key returns a non-NULL pointer when values != NULL.
 */
PVDA_TEST_P(new_glwe_secret_key, values_not_null, PvdaTstParams, default_params_fn)
{
	INIT_PVDA_PARAMS_GLWE(param);

	GLWESecretKey* sk = new_glwe_secret_key(params_glwe);

	PVDA_ASSERT_MSG(PVDA_EQ(int, sk != NULL, 1), "new_glwe_secret_key failed.");

	delete_glwe_secret_key(sk);

	DELETE_PVDA_PARAMS_GLWE;
}

/**
 * @brief Ensures glwe_sk_random_uniform returns a non-NULL pointer when values != NULL.
 */
PVDA_TEST_P(glwe_sk_random_uniform, values_not_null, PvdaTstParams, default_params_fn)
{
	INIT_PVDA_PARAMS_GLWE(param);

	// Create a bivGLWE secret key
	GLWESecretKey* sk = new_glwe_secret_key(params_glwe);

	// Draw uniformly in Zn[X] the bivGLWE secret key's values
	int status = glwe_sk_random_uniform(module, sk, 2);

	// Asserts glwe_sk_random_uniform worked
	PVDA_ASSERT_MSG(PVDA_EQ(int, status, 0), "glwe_sk_random_uniform failed.");

	delete_glwe_secret_key(sk);

	DELETE_PVDA_PARAMS_GLWE;
}

/**
 * @brief Ensures glwe_sk_random_uniform's coefficients are in the provided bounds
 */
PVDA_TEST_P(glwe_sk_random_uniform, values_bounds, PvdaTstParams, default_params_fn)
{
	INIT_PVDA_PARAMS_GLWE(param);

	// Create a bivGLWE secret key
	GLWESecretKey* sk = new_glwe_secret_key(params_glwe);

	int bitsp[] = {1, 2, 3, 4, 5, 6, 7, 11, 13, 32, 33};

	for (size_t b = 0; b < sizeof(bitsp) / sizeof(bitsp[0]); ++b)
	{
		int nb_bits = bitsp[b];
		int status  = glwe_sk_random_uniform(module, sk, nb_bits);

		int64_t lb = -(INT64_C(1) << (nb_bits - 1));
		int64_t ub = -lb - 1;

		PVDA_ASSERT_MSG(PVDA_EQ(int, status, 0), "glwe_sk_random_uniform failed.");

		for (uint64_t i = 0; i < params_glwe->nn * params_glwe->k; ++i)
		{
			PVDA_ASSERT_MSG(sk->values[i] >= lb && sk->values[i] <= ub,
			                "%d bits: value %" PRId64 " out of [%" PRId64 ", %" PRId64 "]", nb_bits, sk->values[i], lb,
			                ub);
		}
	}

	delete_glwe_secret_key(sk);

	DELETE_PVDA_PARAMS_GLWE;
}

/**
 * @brief Ensures glwe_sk_random_binary returns a non-NULL pointer when values != NULL.
 */
PVDA_TEST_P(glwe_sk_random_binary, values_not_null, PvdaTstParams, default_params_fn)
{
	INIT_PVDA_PARAMS_GLWE(param);

	// Create a bivGLWE secret key
	GLWESecretKey* sk = new_glwe_secret_key(params_glwe);

	// Draw uniformly in Zn[X] the bivGLWE secret key's values
	int status = glwe_sk_random_binary(module, sk);

	PVDA_ASSERT_MSG(PVDA_EQ(int, status, 0), "glwe_sk_random_binary failed.");

	delete_glwe_secret_key(sk);

	DELETE_PVDA_PARAMS_GLWE;
}

/**
 * @brief Ensures glwe_sk_random_binary's generated key is actually binary
 */
PVDA_TEST_P(glwe_sk_random_binary, values_binary, PvdaTstParams, default_params_fn)
{
	INIT_PVDA_PARAMS_GLWE(param);

	// Create a bivGLWE secret key
	GLWESecretKey* sk = new_glwe_secret_key(params_glwe);

	int status = glwe_sk_random_binary(module, sk);

	PVDA_ASSERT_MSG(PVDA_EQ(int, status, 0), "glwe_sk_random_binary failed.");

	for (uint64_t i = 0; i < params_glwe->nn * params_glwe->k; ++i)
	{
		PVDA_ASSERT_MSG(sk->values[i] == 0 || sk->values[i] == 1, "Non-binary values");
	}

	delete_glwe_secret_key(sk);

	DELETE_PVDA_PARAMS_GLWE;
}

/**
 * @brief Ensures glwe_sk_random_binary returns a non-NULL pointer when values != NULL.
 */
PVDA_TEST_P(glwe_sk_random_ternary, values_not_null, PvdaTstParams, default_params_fn)
{
	INIT_PVDA_PARAMS_GLWE(param);

	// Create a bivGLWE secret key
	GLWESecretKey* sk = new_glwe_secret_key(params_glwe);

	// Draw uniformly in Zn[X] the bivGLWE secret key's values
	int status = glwe_sk_random_ternary(module, sk);

	// Asserts glwe_sk_random_uniform worked
	PVDA_ASSERT_MSG(PVDA_EQ(int, status, 0), "glwe_sk_random_ternary failed.");

	delete_glwe_secret_key(sk);

	DELETE_PVDA_PARAMS_GLWE;
}

/**
 * @brief Ensures glwe_sk_random_binary's generated key is actually binary
 */
PVDA_TEST_P(glwe_sk_random_ternary, values_ternary, PvdaTstParams, default_params_fn)
{
	INIT_PVDA_PARAMS_GLWE(param);

	// Create a bivGLWE secret key
	GLWESecretKey* sk = new_glwe_secret_key(params_glwe);

	int status = glwe_sk_random_ternary(module, sk);

	PVDA_ASSERT_MSG(PVDA_EQ(int, status, 0), "glwe_sk_random_ternary failed.");

	for (uint64_t i = 0; i < params_glwe->nn * params_glwe->k; ++i)
	{
		PVDA_ASSERT_MSG(sk->values[i] == 0 || sk->values[i] == 1 || sk->values[i] == -1, "Non-binary values");
	}

	delete_glwe_secret_key(sk);

	DELETE_PVDA_PARAMS_GLWE;
}

// =============================================
// |                                           |
// |     Extraction, preparation, edge cases   |
// |                                           |
// =============================================

#define KN 64
#define KK 3

static GLWEParams* key_params(void) { return new_glwe_params(KN, KK, 10, 4 * KK + 4, 0, NOISE_UNIFORM_POWER_OF_TWO); }

PVDA_TEST(glwe_key, new_key_is_zero_and_sized_by_the_parameters)
{
	GLWEParams* params_glwe = key_params();
	GLWESecretKey* sk       = new_glwe_secret_key(params_glwe);
	PVDA_ASSERT(PVDA_EQ(u64, sk->nn, KN));
	PVDA_ASSERT(PVDA_EQ(u64, sk->k, KK));
	for (int i = 0; i < KN * KK; ++i) PVDA_ASSERT(PVDA_EQ(i64, sk->values[i], 0));
	delete_glwe_secret_key(sk);
	delete_glwe_secret_key(NULL);
	delete_glwe_params(params_glwe);
}

PVDA_TEST(glwe_key, extract_poly_views_the_key)
{
	GLWEParams* params_glwe = key_params();
	GLWESecretKey* sk       = new_glwe_secret_key(params_glwe);
	for (int i = 0; i < KN * KK; ++i) sk->values[i] = i;
	for (uint64_t j = 0; j < KK; ++j)
	{
		PvdaZnx* s_j = glwe_sk_extract_poly(sk, j);
		PVDA_ASSERT(PVDA_EQ(ptr, s_j->ptr, sk->values + j * KN));
		PVDA_ASSERT(PVDA_EQ(u64, s_j->nn, KN));
		PVDA_ASSERT(PVDA_EQ(i64, s_j->ptr[0], (int64_t)(j * KN)));
	}
	// A view: writing through it modifies the key
	glwe_sk_extract_poly(sk, KK - 1)->ptr[KN - 1] = -5;
	PVDA_ASSERT(PVDA_EQ(i64, sk->values[KN * KK - 1], -5));
	delete_glwe_secret_key(sk);
	delete_glwe_params(params_glwe);
}

PVDA_TEST(glwe_key, uniform_key_bounds_and_invalid_bits)
{
	GLWEParams* params_glwe = key_params();
	PvdaBackend* module     = pvda_test_backend(KN);
	GLWESecretKey* sk       = new_glwe_secret_key(params_glwe);
	PVDA_ASSERT(PVDA_EQ(int, glwe_sk_random_uniform(module, sk, 1), 0));  // {-1, 0}
	for (int i = 0; i < KN * KK; ++i) PVDA_ASSERT(sk->values[i] == 0 || sk->values[i] == -1);
	PVDA_ASSERT(PVDA_EQ(int, glwe_sk_random_uniform(module, sk, 64), 0));
	PVDA_ASSERT(PVDA_EQ(int, glwe_sk_random_uniform(module, sk, 0), -1));
	PVDA_ASSERT(PVDA_EQ(int, glwe_sk_random_uniform(module, sk, 65), -1));
	delete_glwe_secret_key(sk);
	pvda_backend_free(module);
	delete_glwe_params(params_glwe);
}

PVDA_TEST(glwe_key, sampling_is_sized_by_the_key)
{
	// A key smaller than the ring of the module: only its own k * nn coefficients are written
	GLWEParams* params_glwe = new_glwe_params(16, 1, 10, 4, 0, NOISE_UNIFORM_POWER_OF_TWO);
	PvdaBackend* module     = pvda_test_backend(1024);
	GLWESecretKey* sk       = new_glwe_secret_key(params_glwe);
	PVDA_ASSERT(PVDA_EQ(int, glwe_sk_random_ternary(module, sk), 0));
	PVDA_ASSERT(PVDA_EQ(int, glwe_sk_random_binary(module, sk), 0));
	PVDA_ASSERT(PVDA_EQ(int, glwe_sk_random_uniform(module, sk, 3), 0));
	delete_glwe_secret_key(sk);
	pvda_backend_free(module);
	delete_glwe_params(params_glwe);
}

PVDA_TEST(glwe_key, prepare_copies_coefficients_and_prepares_each_component)
{
	GLWEParams* params_glwe        = key_params();
	PvdaBackend* module            = pvda_test_backend(KN);
	GLWESecretKey* sk              = new_glwe_secret_key(params_glwe);
	GLWESecretKeyPrepared* sk_prep = new_glwe_secret_key_prepared(module, params_glwe);
	PVDA_ASSERT((sk_prep) != NULL);
	PVDA_ASSERT(PVDA_EQ(ptr, (void*)sk_prep->module, module));
	PVDA_ASSERT(PVDA_EQ(u64, sk_prep->nn, KN));
	PVDA_ASSERT(PVDA_EQ(u64, sk_prep->k, KK));

	PVDA_ASSERT(PVDA_EQ(int, glwe_sk_random_ternary(module, sk), 0));
	PVDA_ASSERT(PVDA_EQ(int, glwe_sk_prepare(module, sk_prep, sk), 0));

	int64_t one[KN]     = {1}, got[KN];  // the constant polynomial 1
	PvdaBivView one_biv = {.nn = KN, .nb_limbs = 1, .log2_base = params_glwe->kappa, .stride = KN, .ptr = one};
	PvdaBivView got_biv = {.nn = KN, .nb_limbs = 1, .log2_base = params_glwe->kappa, .stride = KN, .ptr = got};
	PvdaBivDft* dft     = pvdai_biv_dft_new(module, 1);
	for (uint64_t j = 0; j < KK; ++j)
	{
		// Coefficient copy, as a view into the prepared key
		const PvdaZnx* c = glwe_sk_prepared_extract_poly_coefs(sk_prep, j);
		PVDA_ASSERT(PVDA_EQ(ptr, c->ptr, sk_prep->values_coef + j * KN));
		for (int p = 0; p < KN; ++p) PVDA_ASSERT(PVDA_EQ(i64, c->ptr[p], sk->values[j * KN + p]));

		// Prepared component j: s_j * 1 = s_j
		PvdaZnxPrep* s_j = glwe_prepared_sk_extract_poly_prep(sk_prep, j);
		PVDA_ASSERT((s_j) != NULL);
		PVDA_ASSERT(PVDA_EQ(int, pvdai_biv_svp(module, dft, 1, s_j, &one_biv), 0));
		PVDA_ASSERT(PVDA_EQ(int, pvdai_biv_dft_to_coef(module, &got_biv, dft, 1, NULL), 0));
		for (int p = 0; p < KN; ++p)
			PVDA_ASSERT_MSG(PVDA_EQ(i64, got[p], sk->values[j * KN + p]), "component %" PRIu64 " coef %d", j, p);
	}

	pvdai_biv_dft_free(module, dft);
	delete_glwe_secret_key_prepared(sk_prep);
	delete_glwe_secret_key_prepared(NULL);
	delete_glwe_secret_key(sk);
	pvda_backend_free(module);
	delete_glwe_params(params_glwe);
}
