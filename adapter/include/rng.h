#ifndef PVDA_RNG_H
#define PVDA_RNG_H

#include <stddef.h>
#include <stdint.h>

#include "pvda_types.h"

#ifdef __cplusplus
extern "C" {
#endif

/**
 * @file rng.h
 *
 * @brief Random number generation.
 *
 * A PvdaRng is a source of random bytes and the distributions built on them. Each implementation runs in two modes:
 * - system mode (seed == NULL): non-deterministic, the randomness comes from the system source of the
 *   implementation;
 * - seeded mode: deterministic, the same seed always gives the same random stream.
 *
 * | RNG type          | System mode                                          | Seeded mode   |
 * |-------------------|------------------------------------------------------|---------------|
 * | PVDA_RNG_CPU      | OS source (getrandom, arc4random, BCryptGenRandom)   | ChaCha20      |
 * | PVDA_RNG_OPENSSL  | OpenSSL RAND_bytes                                   | AES-256-CTR   |
 *
 * PVDA_RNG_OPENSSL is only available when the project is configured with -DOPENSSL_BACKEND=ON.
 *
 * An implementation only has to provide random bytes: the distributions are derived from them, unless the
 * implementation has its own version.
 *
 * @warning A PvdaRng is not thread-safe: use one per thread.
 * @warning The samplers are not constant-time.
 *
 * All functions returning an int return 0 on success and -1 on failure (including invalid parameters).
 */

/** @brief The available RNG implementations */
typedef enum pvda_rng_type_t {
	PVDA_RNG_CPU,      ///< System randomness of the OS, ChaCha20 when seeded
	PVDA_RNG_OPENSSL,  ///< OpenSSL RAND_bytes, AES-256-CTR when seeded
} PvdaRngType;

/** @brief Opaque random number generator. */
typedef struct pvda_rng PvdaRng;

// =============================================
// |                                           |
// |              Configuration                |
// |                                           |
// =============================================

/**
 * @brief Tells whether an RNG implementation has been compiled in.
 *
 * @retval 1 if the implementation is available, 0 otherwise.
 */
int pvda_rng_is_available(PvdaRngType type);

/** @brief The default RNG type: PVDA_RNG_OPENSSL if available, PVDA_RNG_CPU otherwise. */
PvdaRngType pvda_rng_get_default_type(void);

/**
 * @brief Generates a fresh seed from the randomness source of the operating system.
 *
 * Save it to reproduce the random stream later with pvda_rng_new.
 */
int pvda_seed_sample(PvdaSeed* seed);

// =============================================
// |                                           |
// |              Creation                     |
// |                                           |
// =============================================

/**
 * @brief Creates an RNG.
 *
 * The seed is converted into the seed format of the implementation. The same (type, seed) pair always produces the
 * same random stream.
 *
 * @param type The implementation
 * @param seed The seed, or NULL for system mode
 *
 * @return The RNG, or NULL if type is not available or the initialization fails.
 */
PvdaRng* pvda_rng_new(PvdaRngType type, const PvdaSeed* seed);

/** @brief Frees an RNG and wipes its state. Accepts NULL. */
void pvda_rng_free(PvdaRng* rng);

/** @brief Returns the implementation of an RNG. */
PvdaRngType pvda_rng_get_type(const PvdaRng* rng);

/** @retval 1 if the RNG is seeded (deterministic), 0 if it draws from the system source. */
int pvda_rng_is_seeded(const PvdaRng* rng);

// =============================================
// |                                           |
// |              Distributions                |
// |                                           |
// =============================================

/** @brief Fills buf with n uniformly random bytes. */
int pvda_rng_sample_bytes(PvdaRng* rng, void* buf, size_t n);

/**
 * @brief Samples n integers uniformly in [-2^(nb_bits-1), 2^(nb_bits-1)).
 *
 * @pre 1 <= nb_bits <= 64 (returns -1 otherwise). With nb_bits = 64, all int64_t values are possible.
 */
int pvda_rng_sample_uniform_pow2(PvdaRng* rng, int64_t* res, uint64_t n, uint64_t nb_bits);

/**
 * @brief Samples n integers uniformly in [low, high] (both included), without bias (rejection sampling).
 *
 * @pre low <= high (returns -1 otherwise). The full int64_t range is allowed.
 */
int pvda_rng_sample_uniform(PvdaRng* rng, int64_t* res, uint64_t n, int64_t low, int64_t high);

/** @brief Samples n integers uniformly in {0, 1}. */
int pvda_rng_sample_binary(PvdaRng* rng, int64_t* res, uint64_t n);

/**
 * @brief Samples n integers from the centered binomial distribution of parameter eta.
 *
 * Each sample is (b_1 + ... + b_eta) - (b'_1 + ... + b'_eta) for 2 * eta independent uniform bits, i.e.
 * B(2 * eta, 1/2) - eta. The samples lie in [-eta, eta], with mean 0 and variance eta / 2.
 * eta = 0 gives only zeros. The cost is O(eta) random bits per sample.
 */
int pvda_rng_sample_binomial(PvdaRng* rng, int64_t* res, uint64_t n, uint64_t eta);

/**
 * @brief Samples n reals from the normal distribution of mean mu and standard deviation sigma.
 *
 * Uses the Box-Muller transform on 53-bit uniform doubles.
 *
 * @pre sigma >= 0, mu and sigma finite (returns -1 otherwise).
 */
int pvda_rng_sample_normal(PvdaRng* rng, double* res, uint64_t n, double mu, double sigma);

#ifdef __cplusplus
}
#endif

#endif
