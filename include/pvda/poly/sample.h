#ifndef PVDA_POLY_SAMPLE_H
#define PVDA_POLY_SAMPLE_H

/**
 * @file sample.h
 * @brief Random polynomials, drawn from a PvdaRng.
 */

#include <stdint.h>

#include "pvda/adapter/backend.h"
#include "pvda/adapter/rng.h"
#include "pvda/types/poly.h"

#ifdef __cplusplus
extern "C" {
#endif

/** @brief Coefficients uniform in [-2^(nb_bits-1), 2^(nb_bits-1)), 1 <= nb_bits <= 64. */
int pvda_znx_sample_uniform_pow2(PvdaRng* rng, PvdaZnx* res, uint64_t nb_bits);

/** @brief Coefficients uniform in [low, high], both included. */
int pvda_znx_sample_uniform(PvdaRng* rng, PvdaZnx* res, int64_t low, int64_t high);

/** @brief Coefficients uniform in {0, 1}. */
int pvda_znx_sample_binary(PvdaRng* rng, PvdaZnx* res);

/** @brief Coefficients uniform in {-1, 0, 1}. */
int pvda_znx_sample_ternary(PvdaRng* rng, PvdaZnx* res);

/** @brief Coefficients from the centered binomial distribution of parameter eta, in [-eta, eta]. */
int pvda_znx_sample_binomial(PvdaRng* rng, PvdaZnx* res, uint64_t eta);

/**
 * @brief Coefficients from a normal distribution of mean 0 and standard deviation sigma, rounded to the nearest
 * integers.
 * @retval PVDA_STATUS_INVALID_ARGUMENT if a sample does not fit in an int64_t.
 */
int pvda_znx_sample_normal(PvdaRng* rng, PvdaZnx* res, double sigma);

/** @brief Every word of every coefficient uniform. */
int pvda_znx_mp_sample_uniform(PvdaRng* rng, PvdaZnxMp* res);

/** @brief Coefficients uniform in [low, high), with low < high both finite. */
int pvda_rnx_sample_uniform(PvdaRng* rng, PvdaRnx* res, double low, double high);

/** @brief Coefficients from a normal distribution of mean mu and standard deviation sigma. */
int pvda_rnx_sample_normal(PvdaRng* rng, PvdaRnx* res, double mu, double sigma);

/** @brief Coefficients uniform on the torus. */
int pvda_tnx_sample_uniform(PvdaRng* rng, PvdaTnx* res);

/** @brief Coefficients from a normal distribution of mean 0 and standard deviation sigma, reduced mod 1. */
int pvda_tnx_sample_normal(PvdaRng* rng, PvdaTnx* res, double sigma);

/** @brief Coefficients of every limb uniform in [-2^(nb_bits-1), 2^(nb_bits-1)). */
int pvda_biv_sample_uniform_pow2(const PvdaBackend* be, PvdaRng* rng, const PvdaBivView* res, uint64_t nb_bits);

/** @brief Coefficients of every limb uniform in [-2^(log2_base-1), 2^(log2_base-1)). */
int pvda_biv_sample_uniform(const PvdaBackend* be, PvdaRng* rng, const PvdaBivView* res);

/** @brief res = e mod 1, e drawn from a normal distribution of mean 0 and standard deviation sigma. */
int pvda_biv_sample_normal(const PvdaBackend* be, PvdaRng* rng, const PvdaBivView* res, double sigma);

/** @brief Last limb from the centered binomial distribution of parameter eta, other limbs zero. */
int pvda_biv_sample_binomial(const PvdaBackend* be, PvdaRng* rng, const PvdaBivView* res, uint64_t eta);

/** @brief DFT of size polynomials with coefficients uniform in [-2^(nb_bits-1), 2^(nb_bits-1)). */
int pvda_biv_dft_sample_uniform_pow2(const PvdaBackend* be, PvdaRng* rng, PvdaBivDft* res, uint64_t size,
                                     uint64_t nb_bits);

#ifdef __cplusplus
}
#endif

#endif
