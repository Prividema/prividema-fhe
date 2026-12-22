#ifndef PVDA_GLWE_PARAMS_H
#define PVDA_GLWE_PARAMS_H

/**
 * @file params.h
 * @brief Layout of GLWE ciphertexts.
 */

#include <stdint.h>

#include "pvda/common/api.h"

#ifdef __cplusplus
extern "C" {
#endif

/**
 * @brief Layout of a GLWE ciphertext: k mask polynomials and one body polynomial of nn coefficients, in base
 * 2^log2_base.
 *
 * The mask polynomials have nb_limbs_mask limbs and the body nb_limbs_body limbs, with nb_limbs_body equal to
 * nb_limbs_mask or nb_limbs_mask - 1. Limb i of polynomial j (the body is j = k) starts at coefficient
 * (i * (k + 1) + j) * nn, so the first limbs of a ciphertext are a prefix of its memory. Set by pvda_glwe_params_init
 * and never modified.
 */
typedef struct pvda_glwe_params
{
	uint64_t nn;             ///< Ring dimension
	uint64_t k;              ///< Number of mask polynomials
	uint64_t log2_base;      ///< Bits per limb
	uint64_t nb_limbs;       ///< Limbs of all polynomials, k * nb_limbs_mask + nb_limbs_body
	uint64_t nb_limbs_mask;  ///< Limbs of each mask polynomial
	uint64_t nb_limbs_body;  ///< Limbs of the body polynomial
} PvdaGlweParams;

/**
 * @brief Sets res to the layout of k mask polynomials and one body of nn coefficients, nb_limbs limbs in all.
 * @retval PVDA_STATUS_INVALID_ARGUMENT unless nn >= 1, k >= 1, 1 <= log2_base <= 63 and nb_limbs is k * l + l for
 * some l >= 1 or k * l + l - 1 for some l >= 2, so that the body has at least one limb.
 */
PVDA_API int pvda_glwe_params_init(PvdaGlweParams* res, uint64_t nn, uint64_t k, uint64_t log2_base, uint64_t nb_limbs);

/** @brief 1 if a and b describe the same layout, 0 otherwise. */
PVDA_API int pvda_glwe_params_is_equal(const PvdaGlweParams* a, const PvdaGlweParams* b);

#ifdef __cplusplus
}
#endif

#endif
