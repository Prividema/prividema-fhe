#ifndef PVDA_GLWE_SK_H
#define PVDA_GLWE_SK_H

/**
 * @file sk.h
 * @brief GLWE secret keys, and their prepared form for a backend.
 */

#include <stdint.h>

#include "pvda/adapter/backend.h"
#include "pvda/adapter/rng.h"
#include "pvda/common/api.h"
#include "pvda/glwe/params.h"
#include "pvda/types/poly.h"

#ifdef __cplusplus
extern "C" {
#endif

/** @brief A GLWE secret key: k polynomials of nn integer coefficients, in host memory. */
typedef struct pvda_glwe_sk
{
	uint64_t nn;     ///< Ring dimension
	uint64_t k;      ///< Number of polynomials
	int64_t* coefs;  ///< The k polynomials, one after the other
} PvdaGlweSk;

/** @brief A secret key prepared for products in a backend, with a copy of its coefficients. */
typedef struct pvda_glwe_sk_prep
{
	const PvdaBackend* backend;  ///< Backend that owns prep
	uint64_t nn;                 ///< Ring dimension
	uint64_t k;                  ///< Number of polynomials
	int64_t* coefs;              ///< The k polynomials, one after the other, in host memory
	PvdaZnxPrep** prep;          ///< The k polynomials, prepared
} PvdaGlweSkPrep;

/** @brief Allocates a zero key of params->k polynomials of params->nn coefficients. @return NULL on failure. */
PVDA_API PvdaGlweSk* pvda_glwe_sk_new(const PvdaGlweParams* params);

/** @brief Wipes and frees a key. Accepts NULL. */
PVDA_API void pvda_glwe_sk_free(PvdaGlweSk* sk);

/** @brief Coefficients uniform in [-2^(nb_bits-1), 2^(nb_bits-1)). */
PVDA_API int pvda_glwe_sk_sample_uniform(PvdaRng* rng, PvdaGlweSk* sk, uint64_t nb_bits);

/** @brief Coefficients uniform in {0, 1}. */
PVDA_API int pvda_glwe_sk_sample_binary(PvdaRng* rng, PvdaGlweSk* sk);

/** @brief Coefficients uniform in {-1, 0, 1}. */
PVDA_API int pvda_glwe_sk_sample_ternary(PvdaRng* rng, PvdaGlweSk* sk);

/** @brief Polynomial j of sk, a view into its memory. An empty view (NULL ptr) if j >= k. */
PVDA_API PvdaZnx pvda_glwe_sk_get_poly(const PvdaGlweSk* sk, uint64_t j);

/**
 * @brief Allocates a prepared key for params->k polynomials of params->nn coefficients.
 * @return NULL if params->nn differs from the ring dimension of be, or the allocation fails.
 */
PVDA_API PvdaGlweSkPrep* pvda_glwe_sk_prep_new(const PvdaBackend* be, const PvdaGlweParams* params);

/** @brief Wipes the host coefficients of a prepared key and frees it, before its backend is freed. Accepts NULL. */
PVDA_API void pvda_glwe_sk_prep_free(PvdaGlweSkPrep* sk);

/** @brief res = sk, prepared. */
PVDA_API int pvda_glwe_sk_prepare(const PvdaBackend* be, PvdaGlweSkPrep* res, const PvdaGlweSk* sk);

/** @brief Polynomial j of sk, prepared. NULL if j >= k. */
PVDA_API const PvdaZnxPrep* pvda_glwe_sk_prep_get_poly(const PvdaGlweSkPrep* sk, uint64_t j);

/** @brief Coefficients of polynomial j of sk, a view into its memory, to be read only. An empty view (NULL ptr) if
 * j >= k. */
PVDA_API PvdaZnx pvda_glwe_sk_prep_get_coef(const PvdaGlweSkPrep* sk, uint64_t j);

#ifdef __cplusplus
}
#endif

#endif
