#ifndef PVDA_TESTS_RANDOM_PARAMS_H
#define PVDA_TESTS_RANDOM_PARAMS_H

/**
 * @file random_params.h
 *
 * @brief Random parameters for the property tests, drawn from the stream of the running test (see pvda_test.h).
 */

#include <stdint.h>

#include "pvda/adapter/backend.h"
#include "pvda/glwe/glwe.h"
#include "pvda/glwe/params.h"
#include "pvda/glwe/sk.h"
#include "pvda/poly/sample.h"
#include "pvda/types/poly.h"

/** @brief An integer in [low, high], both included. */
uint64_t pvda_test_rand_range(uint64_t low, uint64_t high);

/** @brief A power of two in [2^log2_low, 2^log2_high]. */
uint64_t pvda_test_rand_pow2(uint64_t log2_low, uint64_t log2_high);

/** @brief A layout of nn coefficients with k <= max_k, the given base, and at least min_bits bits in the body. */
PvdaGlweParams pvda_test_rand_glwe_params(uint64_t nn, uint64_t max_k, uint64_t log2_base, uint64_t min_bits);

/** @brief A noise of a random type, of standard deviation sigma. */
PvdaNoise pvda_test_rand_noise(double sigma);

/** @brief res = u · a mod X^nn + 1, coefficient by coefficient, modulo 2^64. */
void pvda_test_negacyclic_mul(PvdaTnx* res, const PvdaZnx* u, const PvdaTnx* a);

/** @brief res = a(X^p) mod X^nn + 1, for an odd p. */
void pvda_test_automorphism(PvdaTnx* res, const PvdaTnx* a, int64_t p);

/** @brief The largest distance on the torus between the coefficients of a and b. */
double pvda_test_torus_distance(const PvdaTnx* a, const PvdaTnx* b);

/** @brief A backend with a random key and a random noise for ciphertexts of layout params. */
typedef struct
{
	PvdaBackend* be;
	PvdaGlweParams params;
	PvdaNoise noise;
	PvdaGlweSk* sk;
	PvdaGlweSkPrep* prep;
	double max_err;  ///< Bound on the error of a fresh encryption of a TnX message, on the torus
	double stdev;    ///< Bound on the standard deviation of the noise and the rounding of a fresh encryption
} PvdaTestKey;

/**
 * @brief A key of small coefficients (binary, ternary or 3 bits), and a noise of 1 to 16 units of the last limb of the
 * mask, or none.
 * @pre params->log2_base >= 9
 */
PvdaTestKey pvda_test_key_new(uint64_t nn, const PvdaGlweParams* params);
void pvda_test_key_free(PvdaTestKey* key);

/** @brief A new encryption of m under key. */
PvdaGlwe* pvda_test_key_encrypt(const PvdaTestKey* key, const PvdaTnx* m);

/** @brief Asserts that a decrypts to expected under key, with an error of at most max_err on the torus. */
void pvda_test_key_check(const PvdaTestKey* key, const PvdaGlweView* a, const PvdaTnx* expected, double max_err);

#endif
