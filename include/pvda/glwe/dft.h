#ifndef PVDA_GLWE_DFT_H
#define PVDA_GLWE_DFT_H

/**
 * @file dft.h
 * @brief GLWE ciphertexts in the DFT domain.
 *
 * An output may be the same object as an input.
 */

#include "pvda/adapter/backend.h"
#include "pvda/common/api.h"
#include "pvda/glwe/glwe.h"
#include "pvda/glwe/params.h"
#include "pvda/types/poly.h"

#ifdef __cplusplus
extern "C" {
#endif

/** @brief A GLWE ciphertext in the DFT domain, one DFT polynomial per limb, in memory order. */
typedef struct pvda_glwe_dft
{
	const PvdaBackend* backend;  ///< Backend that owns dft
	PvdaGlweParams params;       ///< Layout
	PvdaBivDft* dft;             ///< params.nb_limbs DFT polynomials
} PvdaGlweDft;

/**
 * @brief Allocates a ciphertext in the DFT domain with the layout params.
 * @return NULL if params is not a layout of pvda_glwe_params_init, params->nn differs from the ring dimension of be,
 * or the allocation fails.
 */
PVDA_API PvdaGlweDft* pvda_glwe_dft_new(const PvdaBackend* be, const PvdaGlweParams* params);

/** @brief Frees a ciphertext in the DFT domain, before its backend is freed. Accepts NULL. */
PVDA_API void pvda_glwe_dft_free(PvdaGlweDft* a);

/** @brief res = DFT(a), limb by limb. */
PVDA_API int pvda_glwe_coef_to_dft(const PvdaBackend* be, PvdaGlweDft* res, const PvdaGlweView* a);

/** @brief res = DFT^-1(a), limb by limb, rounded to the nearest integers. */
PVDA_API int pvda_glwe_dft_to_coef(const PvdaBackend* be, const PvdaGlweView* res, const PvdaGlweDft* a);

/** @brief res = a + b, limb by limb. */
PVDA_API int pvda_glwe_dft_add(const PvdaBackend* be, PvdaGlweDft* res, const PvdaGlweDft* a, const PvdaGlweDft* b);

/** @brief res = u · a, limb by limb, for a prepared polynomial u. */
PVDA_API int pvda_glwe_dft_mul_poly(const PvdaBackend* be, PvdaGlweDft* res, const PvdaGlweDft* a,
                                    const PvdaZnxPrep* u);

#ifdef __cplusplus
}
#endif

#endif
