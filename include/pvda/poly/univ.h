#ifndef PVDA_POLY_UNIV_H
#define PVDA_POLY_UNIV_H

/**
 * @file univ.h
 * @brief Univariate polynomials in host memory, and their DFT and prepared forms.
 *
 * An output may be the same object as an input.
 */

#include <stdint.h>

#include "pvda/adapter/backend.h"
#include "pvda/common/api.h"
#include "pvda/types/poly.h"

#ifdef __cplusplus
extern "C" {
#endif

/** @brief Allocates a zero polynomial of nn coefficients. @return NULL if nn is 0 or the allocation fails. */
PVDA_API PvdaZnx* pvda_znx_new(uint64_t nn);

/** @brief Frees a polynomial. Accepts NULL. */
PVDA_API void pvda_znx_free(PvdaZnx* a);

/** @brief Allocates a zero polynomial of nn coefficients. @return NULL if nn is 0 or the allocation fails. */
PVDA_API PvdaTnx* pvda_tnx_new(uint64_t nn);

/** @brief Frees a polynomial. Accepts NULL. */
PVDA_API void pvda_tnx_free(PvdaTnx* a);

/** @brief Allocates a zero polynomial of nn coefficients. @return NULL if nn is 0 or the allocation fails. */
PVDA_API PvdaRnx* pvda_rnx_new(uint64_t nn);

/** @brief Frees a polynomial. Accepts NULL. */
PVDA_API void pvda_rnx_free(PvdaRnx* a);

/**
 * @brief Allocates a zero polynomial of nn coefficients of nb_words words.
 * @return NULL if nn or nb_words is 0, or if the allocation fails.
 */
PVDA_API PvdaZnxMp* pvda_znx_mp_new(uint64_t nn, uint64_t nb_words);

/** @brief Frees a polynomial. Accepts NULL. */
PVDA_API void pvda_znx_mp_free(PvdaZnxMp* a);

/** @brief res = a. @retval PVDA_STATUS_SIZE_MISMATCH if the numbers of coefficients differ. */
PVDA_API int pvda_znx_copy(PvdaZnx* res, const PvdaZnx* a);

/** @brief res = a. @retval PVDA_STATUS_SIZE_MISMATCH if the numbers of coefficients differ. */
PVDA_API int pvda_tnx_copy(PvdaTnx* res, const PvdaTnx* a);

/** @brief res = a. @retval PVDA_STATUS_SIZE_MISMATCH if the numbers of coefficients differ. */
PVDA_API int pvda_rnx_copy(PvdaRnx* res, const PvdaRnx* a);

/** @brief Sets every coefficient to 0. */
PVDA_API void pvda_znx_zero(PvdaZnx* res);

/** @brief Sets every coefficient to 0. */
PVDA_API void pvda_tnx_zero(PvdaTnx* res);

/** @brief Sets every coefficient to 0. */
PVDA_API void pvda_rnx_zero(PvdaRnx* res);

/**
 * @brief res = a mod 1, as a torus polynomial (a 64-bit fixed-point value in [0, 1)).
 * @retval PVDA_STATUS_SIZE_MISMATCH if the numbers of coefficients differ.
 */
PVDA_API int pvda_rnx_to_tnx(PvdaTnx* res, const PvdaRnx* a);

/**
 * @brief res = a, read as a signed value in [-1/2, 1/2).
 * @retval PVDA_STATUS_SIZE_MISMATCH if the numbers of coefficients differ.
 */
PVDA_API int pvda_tnx_to_rnx(PvdaRnx* res, const PvdaTnx* a);

/**
 * @brief res = a, sign-extended to res->nb_words words.
 * @retval PVDA_STATUS_SIZE_MISMATCH if the numbers of coefficients differ.
 */
PVDA_API int pvda_znx_to_znx_mp(PvdaZnxMp* res, const PvdaZnx* a);

/**
 * @brief res = the low word of each coefficient of a.
 * @retval PVDA_STATUS_SIZE_MISMATCH if the numbers of coefficients differ.
 * @retval PVDA_STATUS_INVALID_ARGUMENT if a coefficient does not fit in an int64_t (res is still written).
 */
PVDA_API int pvda_znx_mp_to_znx(PvdaZnx* res, const PvdaZnxMp* a);

/** @brief Allocates a polynomial in the DFT domain. @return NULL on failure. */
PVDA_API PvdaZnxDft* pvda_znx_dft_new(const PvdaBackend* be);

/** @brief Frees a polynomial in the DFT domain. Accepts NULL. */
PVDA_API void pvda_znx_dft_free(const PvdaBackend* be, PvdaZnxDft* a);

/** @brief res = DFT(a). */
PVDA_API int pvda_znx_coef_to_dft(const PvdaBackend* be, PvdaZnxDft* res, const PvdaZnx* a);

/** @brief res = DFT^-1(a), rounded to the nearest integers. */
PVDA_API int pvda_znx_dft_to_coef(const PvdaBackend* be, PvdaZnx* res, const PvdaZnxDft* a);

/** @brief Allocates a polynomial prepared as the scalar of a product. @return NULL on failure. */
PVDA_API PvdaZnxPrep* pvda_znx_prep_new(const PvdaBackend* be);

/** @brief Frees a prepared polynomial. Accepts NULL. */
PVDA_API void pvda_znx_prep_free(const PvdaBackend* be, PvdaZnxPrep* a);

/** @brief Prepares a as the scalar of a product. */
PVDA_API int pvda_znx_coef_to_prep(const PvdaBackend* be, PvdaZnxPrep* res, const PvdaZnx* a);

#ifdef __cplusplus
}
#endif

#endif
