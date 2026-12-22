#ifndef PVDA_POLY_SAMPLE_H
#define PVDA_POLY_SAMPLE_H

/**
 * @file sample.h
 * @brief Random polynomials, drawn from a PvdaRng.
 */

#include <stdint.h>

#include "pvda/adapter/backend.h"
#include "pvda/adapter/rng.h"
#include "pvda/common/api.h"
#include "pvda/types/poly.h"

#ifdef __cplusplus
extern "C" {
#endif

/** @brief Coefficients uniform in [-2^(nb_bits-1), 2^(nb_bits-1)), 1 <= nb_bits <= 64. */
PVDA_API int pvda_znx_sample_uniform_pow2(PvdaRng* rng, PvdaZnx* res, uint64_t nb_bits);

/** @brief Coefficients uniform in [low, high], both included. */
PVDA_API int pvda_znx_sample_uniform(PvdaRng* rng, PvdaZnx* res, int64_t low, int64_t high);

/** @brief Coefficients uniform in {0, 1}. */
PVDA_API int pvda_znx_sample_binary(PvdaRng* rng, PvdaZnx* res);

/** @brief Coefficients uniform in {-1, 0, 1}. */
PVDA_API int pvda_znx_sample_ternary(PvdaRng* rng, PvdaZnx* res);

/** @brief Coefficients from the centered binomial distribution of parameter eta, in [-eta, eta]. */
PVDA_API int pvda_znx_sample_binomial(PvdaRng* rng, PvdaZnx* res, uint64_t eta);

/**
 * @brief Coefficients from a normal distribution of mean 0 and standard deviation sigma, rounded to the nearest
 * integers.
 * @retval PVDA_STATUS_INVALID_ARGUMENT if a sample does not fit in an int64_t.
 */
PVDA_API int pvda_znx_sample_normal(PvdaRng* rng, PvdaZnx* res, double sigma);

/** @brief Every word of every coefficient uniform. */
PVDA_API int pvda_znx_mp_sample_uniform(PvdaRng* rng, PvdaZnxMp* res);

/** @brief Coefficients uniform in [low, high), with low < high both finite. */
PVDA_API int pvda_rnx_sample_uniform(PvdaRng* rng, PvdaRnx* res, double low, double high);

/** @brief Coefficients from a normal distribution of mean mu and standard deviation sigma. */
PVDA_API int pvda_rnx_sample_normal(PvdaRng* rng, PvdaRnx* res, double mu, double sigma);

/** @brief Coefficients uniform on the torus. */
PVDA_API int pvda_tnx_sample_uniform(PvdaRng* rng, PvdaTnx* res);

/** @brief Coefficients from a normal distribution of mean 0 and standard deviation sigma, reduced mod 1. */
PVDA_API int pvda_tnx_sample_normal(PvdaRng* rng, PvdaTnx* res, double sigma);

/** @brief Coefficients of every limb uniform in [-2^(nb_bits-1), 2^(nb_bits-1)). */
PVDA_API int pvda_biv_sample_uniform_pow2(const PvdaBackend* be, PvdaRng* rng, const PvdaBivView* res,
                                          uint64_t nb_bits);

/** @brief Coefficients of every limb uniform in [-2^(log2_base-1), 2^(log2_base-1)). */
PVDA_API int pvda_biv_sample_uniform(const PvdaBackend* be, PvdaRng* rng, const PvdaBivView* res);

/** @brief res = e mod 1, e drawn from a normal distribution of mean 0 and standard deviation sigma. */
PVDA_API int pvda_biv_sample_normal(const PvdaBackend* be, PvdaRng* rng, const PvdaBivView* res, double sigma);

/** @brief Last limb from the centered binomial distribution of parameter eta, other limbs zero. */
PVDA_API int pvda_biv_sample_binomial(const PvdaBackend* be, PvdaRng* rng, const PvdaBivView* res, uint64_t eta);

/** @brief Noise distributions, on the torus. */
typedef enum pvda_noise_type {
	PVDA_NOISE_UNIFORM_POW2,  ///< Uniform in [-2^(b-1), 2^(b-1)), b = ceil(log2(sqrt(3) * sigma)), stdev in [sigma/2, sigma)
	PVDA_NOISE_UNIFORM,       ///< Uniform in [-B, B], with B chosen from sigma
	PVDA_NOISE_BINOMIAL,  ///< Centered binomial of variance n/4, with n chosen from sigma
	PVDA_NOISE_NORMAL     ///< Rounded normal (Box-Muller, not constant-time)
} PvdaNoiseType;

/** @brief A noise distribution of standard deviation about sigma on the torus. sigma = 0 means no noise. */
typedef struct pvda_noise
{
	PvdaNoiseType type;
	double sigma;
} PvdaNoise;

/**
 * @brief Noise in the last limb of res, other limbs zero.
 *
 * The distribution is scaled to the precision of res, 2^-(log2_base * nb_limbs).
 * @retval PVDA_STATUS_INVALID_ARGUMENT if sigma is negative or not finite, below that precision, or too large for the
 * 64-bit coefficients of the last limb. PVDA_NOISE_BINOMIAL is limited to 2^14 units of the last limb.
 */
PVDA_API int pvda_biv_sample_noise(const PvdaBackend* be, PvdaRng* rng, const PvdaBivView* res, const PvdaNoise* noise);

/**
 * @brief Standard deviation, on the torus, of the noise pvda_biv_sample_noise draws at a precision of 2^-precision_bits.
 * @return NaN for PVDA_NOISE_UNIFORM_POW2 or an invalid noise.
 */
PVDA_API double pvda_noise_get_stdev(const PvdaNoise* noise, uint64_t precision_bits);

/** @brief DFT of size polynomials with coefficients uniform in [-2^(nb_bits-1), 2^(nb_bits-1)). */
PVDA_API int pvda_biv_dft_sample_uniform_pow2(const PvdaBackend* be, PvdaRng* rng, PvdaBivDft* res, uint64_t size,
                                              uint64_t nb_bits);

#ifdef __cplusplus
}
#endif

#endif
