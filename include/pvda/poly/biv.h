#ifndef PVDA_POLY_BIV_H
#define PVDA_POLY_BIV_H

/**
 * @file biv.h
 * @brief Bivariate polynomials (limbs in base 2^log2_base): allocation, arithmetic, conversions and transforms.
 *
 * Every function taking a backend checks that the views it is given have the ring dimension of the backend and
 * belong to it, except the input of pvda_biv_copy. Unless stated otherwise, missing input limbs are read as zero,
 * extra output limbs are set to zero, and an output may be the same view as an input.
 */

#include <stdint.h>

#include "pvda/adapter/backend.h"
#include "pvda/common/api.h"
#include "pvda/types/poly.h"

#ifdef __cplusplus
extern "C" {
#endif

/**
 * @brief Allocates a zero bivariate polynomial of nb_limbs limbs of the ring dimension of the backend.
 * @return NULL if nb_limbs or log2_base is 0, if log2_base exceeds 63, or if the allocation fails.
 */
PVDA_API PvdaBiv* pvda_biv_new(const PvdaBackend* be, uint64_t nb_limbs, uint64_t log2_base);

/** @brief Frees a bivariate polynomial, before its backend is freed. Accepts NULL. */
PVDA_API void pvda_biv_free(PvdaBiv* a);

/**
 * @brief res = a. a can belong to another backend of the same ring dimension: this is how data moves between
 * backends.
 */
PVDA_API int pvda_biv_copy(const PvdaBackend* be, const PvdaBivView* res, const PvdaBivView* a);

/** @brief Sets every coefficient of res to 0. */
PVDA_API int pvda_biv_zero(const PvdaBackend* be, const PvdaBivView* res);

/** @brief Writes res from the host buffer src of res->nb_limbs limbs of res->nn coefficients, limb by limb. */
PVDA_API int pvda_biv_load(const PvdaBackend* be, const PvdaBivView* res, const int64_t* src);

/** @brief Reads a into the host buffer dst of a->nb_limbs limbs of a->nn coefficients, limb by limb. */
PVDA_API int pvda_biv_store(const PvdaBackend* be, int64_t* dst, const PvdaBivView* a);

// The limb by limb operations assume that their operands have the same base, and do not check it.

/** @brief res = a + b, limb by limb. */
PVDA_API int pvda_biv_add(const PvdaBackend* be, const PvdaBivView* res, const PvdaBivView* a, const PvdaBivView* b);

/** @brief res = a - b, limb by limb. */
PVDA_API int pvda_biv_sub(const PvdaBackend* be, const PvdaBivView* res, const PvdaBivView* a, const PvdaBivView* b);

/** @brief res = -a, limb by limb. */
PVDA_API int pvda_biv_neg(const PvdaBackend* be, const PvdaBivView* res, const PvdaBivView* a);

/** @brief res = a(X^p), limb by limb. */
PVDA_API int pvda_biv_automorphism(const PvdaBackend* be, const PvdaBivView* res, const PvdaBivView* a, int64_t p);

/** @brief res = X^p · a, limb by limb. */
PVDA_API int pvda_biv_rotate(const PvdaBackend* be, const PvdaBivView* res, const PvdaBivView* a, int64_t p);

/**
 * @brief res = a with carries propagated across limbs, so that every limb lies in [-2^(log2_base-1),
 * 2^(log2_base-1)).
 *
 * When res has fewer limbs than a, the dropped limbs are rounded into the last limb of res. One dropped limb is rounded
 * to nearest, ties up. With more, the error can exceed half a unit of the last limb by up to 1 / (2 (2^log2_base - 1)).
 * For uniform limbs, the mean error is positive, about 1 / (2 (2^log2_base - 1)) units.
 * @retval PVDA_STATUS_INVALID_ARGUMENT if res and a have different bases.
 */
PVDA_API int pvda_biv_normalize(const PvdaBackend* be, const PvdaBivView* res, const PvdaBivView* a);

// The conversions return PVDA_STATUS_INVALID_ARGUMENT if bit_offset exceeds 2^30 in absolute value.

/**
 * @brief res = a / 2^bit_offset mod 1, decomposed into the limbs of res.
 *
 * The limbs lie in [-2^(log2_base-1), 2^(log2_base-1)]. The bits below the last limb of res are rounded, with an error
 * of at most 2^(log2_base-1) / (2^log2_base - 1) units of that limb.
 */
PVDA_API int pvda_rnx_to_biv(const PvdaBackend* be, const PvdaBivView* res, const PvdaRnx* a, int64_t bit_offset);

/**
 * @brief res = a / 2^bit_offset mod 1, decomposed into the limbs of res.
 *
 * The least significant bit of each coefficient of a, read as a signed value, is dropped (towards 0). The limbs and the
 * rounding below the last limb of res are those of pvda_rnx_to_biv.
 */
PVDA_API int pvda_tnx_to_biv(const PvdaBackend* be, const PvdaBivView* res, const PvdaTnx* a, int64_t bit_offset);

/**
 * @brief res = a / 2^bit_offset mod 1, decomposed into the limbs of res.
 *
 * Only meaningful for bit_offset >= 1. The coefficients of a must lie in (-2^62, 2^62). The limbs and the rounding below
 * the last limb of res are those of pvda_rnx_to_biv.
 */
PVDA_API int pvda_znx_to_biv(const PvdaBackend* be, const PvdaBivView* res, const PvdaZnx* a, int64_t bit_offset);

/**
 * @brief res = a / 2^bit_offset mod 1, decomposed into the limbs of res. bit_offset can be negative.
 *
 * With bit_offset = 64 · a->nb_words, a is read as a torus polynomial of denominator 2^(64 · nb_words). The value is
 * rounded to the nearest multiple of 2^(-log2_base · res->nb_limbs), ties up, and the limbs are normalized.
 */
PVDA_API int pvda_znx_mp_to_biv(const PvdaBackend* be, const PvdaBivView* res, const PvdaZnxMp* a, int64_t bit_offset);

/**
 * @brief res = a(X, 2^-log2_base) · 2^bit_offset mod 1. The bits of each limb below 2^-64 are dropped.
 */
PVDA_API int pvda_biv_to_tnx(const PvdaBackend* be, PvdaTnx* res, const PvdaBivView* a, int64_t bit_offset);

/** @brief res = a(X, 2^-log2_base) · 2^bit_offset, in double precision. */
PVDA_API int pvda_biv_to_rnx(const PvdaBackend* be, PvdaRnx* res, const PvdaBivView* a, int64_t bit_offset);

/**
 * @brief res = round(a(X, 2^-log2_base) · 2^bit_offset) mod 2^(64 · res->nb_words). bit_offset can be negative.
 *
 * Exact when log2_base · a->nb_limbs <= bit_offset.
 */
PVDA_API int pvda_biv_to_znx_mp(const PvdaBackend* be, PvdaZnxMp* res, const PvdaBivView* a, int64_t bit_offset);

/** @brief Allocates size polynomials in the DFT domain. @return NULL on failure. */
PVDA_API PvdaBivDft* pvda_biv_dft_new(const PvdaBackend* be, uint64_t size);

/** @brief Frees polynomials in the DFT domain. Accepts NULL. */
PVDA_API void pvda_biv_dft_free(const PvdaBackend* be, PvdaBivDft* a);

/** @brief DFT of the limbs of a into the res_size polynomials of res. */
PVDA_API int pvda_biv_coef_to_dft(const PvdaBackend* be, PvdaBivDft* res, const PvdaBivView* a, uint64_t res_size);

/**
 * @brief Inverse DFT of the a_size polynomials of a into the limbs of res, rounded to the nearest integers and not
 * normalized.
 * @pre res->stride == res->nn
 */
PVDA_API int pvda_biv_dft_to_coef(const PvdaBackend* be, const PvdaBivView* res, const PvdaBivDft* a, uint64_t a_size);

/** @brief Allocates size polynomials prepared as one row of a vector-matrix product. @return NULL on failure. */
PVDA_API PvdaBivPrep* pvda_biv_prep_new(const PvdaBackend* be, uint64_t size);

/** @brief Frees prepared polynomials. Accepts NULL. */
PVDA_API void pvda_biv_prep_free(const PvdaBackend* be, PvdaBivPrep* a);

/** @brief Prepares the limbs of a into the res_size polynomials of res. */
PVDA_API int pvda_biv_coef_to_prep(const PvdaBackend* be, PvdaBivPrep* res, const PvdaBivView* a, uint64_t res_size);

#ifdef __cplusplus
}
#endif

#endif
