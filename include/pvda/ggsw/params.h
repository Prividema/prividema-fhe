#ifndef PVDA_GGSW_PARAMS_H
#define PVDA_GGSW_PARAMS_H

/**
 * @file params.h
 * @brief Layouts of GGSW and gadget ciphertexts.
 */

#include <stdint.h>

#include "pvda/common/api.h"
#include "pvda/glwe/params.h"

#ifdef __cplusplus
extern "C" {
#endif

/**
 * @brief Layout of a GGSW ciphertext: one GLWE row of layout row per limb of the GLWE layout in.
 *
 * An external product takes a GLWE of layout in. Row i * (in.k + 1) + j encrypts -m * s_j * 2^(-in.log2_base * (i+1))
 * for j < in.k and m * 2^(-in.log2_base * (i+1)) for j = in.k.
 */
typedef struct pvda_ggsw_params
{
	PvdaGlweParams in;   ///< Layout of the GLWE an external product decomposes, one row per limb
	PvdaGlweParams row;  ///< Layout of each row
} PvdaGgswParams;

/**
 * @brief Sets res to the GGSW layout of in and row.
 * @retval PVDA_STATUS_INVALID_ARGUMENT if in or row is not a layout of pvda_glwe_params_init, in and row have
 * different nn, or in.k > row.k.
 */
PVDA_API int pvda_ggsw_params_init(PvdaGgswParams* res, const PvdaGlweParams* in, const PvdaGlweParams* row);

/** @brief 1 if a and b describe the same layout, 0 otherwise. */
PVDA_API int pvda_ggsw_params_is_equal(const PvdaGgswParams* a, const PvdaGgswParams* b);

/**
 * @brief Layout of a gadget ciphertext: nb_limbs GLWE rows of layout row, row i encrypting m * 2^(-log2_base * (i+1)).
 *
 * A gadget product takes a bivariate of nb_limbs limbs in base 2^log2_base.
 */
typedef struct pvda_gadget_params
{
	PvdaGlweParams row;  ///< Layout of each row
	uint64_t log2_base;  ///< Bits per limb of the bivariate a product decomposes
	uint64_t nb_limbs;   ///< Number of rows, and of limbs of that bivariate
} PvdaGadgetParams;

/**
 * @brief Sets res to the gadget layout of nb_limbs rows of layout row.
 * @retval PVDA_STATUS_INVALID_ARGUMENT unless row is a layout of pvda_glwe_params_init, 1 <= log2_base <= 63 and
 * nb_limbs >= 1.
 */
PVDA_API int pvda_gadget_params_init(PvdaGadgetParams* res, const PvdaGlweParams* row, uint64_t log2_base,
                                     uint64_t nb_limbs);

/** @brief 1 if a and b describe the same layout, 0 otherwise. */
PVDA_API int pvda_gadget_params_is_equal(const PvdaGadgetParams* a, const PvdaGadgetParams* b);

#ifdef __cplusplus
}
#endif

#endif
