#ifndef PVDA_GGSW_GADGET_H
#define PVDA_GGSW_GADGET_H

/**
 * @file gadget.h
 * @brief Gadget ciphertexts: allocation, encryption, preparation and the gadget product.
 *
 * An output may be the same object as an input, unless stated otherwise.
 */

#include <stdint.h>

#include "pvda/adapter/backend.h"
#include "pvda/adapter/rng.h"
#include "pvda/common/api.h"
#include "pvda/ggsw/params.h"
#include "pvda/glwe/dft.h"
#include "pvda/glwe/glwe.h"
#include "pvda/glwe/sk.h"
#include "pvda/poly/sample.h"
#include "pvda/types/poly.h"

#ifdef __cplusplus
extern "C" {
#endif

/** @brief A gadget ciphertext, its rows one after the other in memory owned by its backend. */
typedef struct pvda_gadget
{
	const PvdaBackend* backend;  ///< Backend that owns the memory
	PvdaGadgetParams params;     ///< Layout
	int64_t* ptr;                ///< params.nb_limbs rows of params.row.nb_limbs limbs
} PvdaGadget;

/** @brief A gadget ciphertext prepared for gadget products. */
typedef struct pvda_gadget_prep
{
	const PvdaBackend* backend;  ///< Backend that owns the prepared matrix
	PvdaGadgetParams params;     ///< Layout
	PvdaMatPrep* mat;            ///< One matrix row per gadget row
} PvdaGadgetPrep;

/**
 * @brief Allocates a zero gadget ciphertext.
 * @return NULL if params is not a valid layout, params->row.nn differs from the ring dimension of be, or the
 * allocation fails.
 */
PVDA_API PvdaGadget* pvda_gadget_new(const PvdaBackend* be, const PvdaGadgetParams* params);

/** @brief Frees a ciphertext, before its backend is freed. Accepts NULL. */
PVDA_API void pvda_gadget_free(PvdaGadget* a);

/** @brief GLWE view of row i of a. An empty view (NULL ptr) if i >= params.nb_limbs. */
PVDA_API PvdaGlweView pvda_gadget_get_row(const PvdaGadget* a, uint64_t i);

/** @brief res = gadget encryption of m under sk (see PvdaGadgetParams). */
PVDA_API int pvda_gadget_encrypt(const PvdaBackend* be, PvdaRng* rng, PvdaGadget* res, const PvdaGlweSkPrep* sk,
                                 const PvdaZnx* m, const PvdaNoise* noise);

/**
 * @brief res = GLWE encryption of d gadgets of layout params packed in one polynomial, for pvda_gadget_expand.
 *
 * Coefficient i * d + r holds coefficient r of m at the precision of row i, scaled by 2^-ceil(log2(d * nb_limbs)).
 * res has the layout params->row.
 * @retval PVDA_STATUS_INVALID_ARGUMENT if params is not a valid layout, d is 0, d exceeds m->nn, d * params->nb_limbs
 * exceeds the ring dimension, or sk or res belongs to another backend.
 */
PVDA_API int pvda_gadget_encrypt_packed(const PvdaBackend* be, PvdaRng* rng, const PvdaGlweView* res,
                                        const PvdaGadgetParams* params, const PvdaGlweSkPrep* sk, const PvdaZnx* m,
                                        uint64_t d, const PvdaNoise* noise);

/**
 * @brief Allocates a prepared gadget ciphertext.
 * @return NULL if params is not a valid layout, params->row.nn differs from the ring dimension of be, or the
 * allocation fails.
 */
PVDA_API PvdaGadgetPrep* pvda_gadget_prep_new(const PvdaBackend* be, const PvdaGadgetParams* params);

/** @brief Frees a prepared ciphertext, before its backend is freed. Accepts NULL. */
PVDA_API void pvda_gadget_prep_free(PvdaGadgetPrep* a);

/** @brief res = a, prepared. */
PVDA_API int pvda_gadget_prepare(const PvdaBackend* be, PvdaGadgetPrep* res, const PvdaGadget* a);

/**
 * @brief res = a ⊡ b, the gadget product of a bivariate of base 2^b->params.log2_base (fewer limbs read as zero) by a
 * prepared gadget, in the coefficient domain. res has the layout b->params.row.
 *
 * The noise of the result grows with the limbs of a, which should be normalized. The result is not normalized.
 */
PVDA_API int pvda_biv_gadget_product(const PvdaBackend* be, const PvdaGlweView* res, const PvdaBivView* a,
                                     const PvdaGadgetPrep* b);

/**
 * @brief res = a ⊡ b, a holding b->params.nb_limbs limbs in the DFT domain, with the result in the DFT domain.
 * @pre a does not overlap res (PVDA_STATUS_INVALID_ARGUMENT if a is res->dft).
 */
PVDA_API int pvda_biv_dft_gadget_product(const PvdaBackend* be, PvdaGlweDft* res, const PvdaBivDft* a,
                                         const PvdaGadgetPrep* b);

/** @brief res = a ⊡ b, a holding b->params.nb_limbs prepared limbs, with the result in the DFT domain. */
PVDA_API int pvda_biv_prep_gadget_product(const PvdaBackend* be, PvdaGlweDft* res, const PvdaBivPrep* a,
                                          const PvdaGadgetPrep* b);

#ifdef __cplusplus
}
#endif

#endif
