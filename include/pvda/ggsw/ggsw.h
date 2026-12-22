#ifndef PVDA_GGSW_GGSW_H
#define PVDA_GGSW_GGSW_H

/**
 * @file ggsw.h
 * @brief GGSW ciphertexts: allocation, encryption, arithmetic, preparation and the external product.
 */

#include <stdint.h>

#include "pvda/adapter/backend.h"
#include "pvda/adapter/rng.h"
#include "pvda/ggsw/params.h"
#include "pvda/glwe/dft.h"
#include "pvda/glwe/glwe.h"
#include "pvda/glwe/sk.h"
#include "pvda/poly/sample.h"
#include "pvda/types/poly.h"

#ifdef __cplusplus
extern "C" {
#endif

/** @brief A GGSW ciphertext, its rows one after the other in memory owned by its backend. */
typedef struct pvda_ggsw
{
	const PvdaBackend* backend;  ///< Backend that owns the memory
	PvdaGgswParams params;       ///< Layout
	int64_t* ptr;                ///< params.in.nb_limbs rows of params.row.nb_limbs limbs
} PvdaGgsw;

/** @brief A GGSW ciphertext prepared for external products. */
typedef struct pvda_ggsw_prep
{
	const PvdaBackend* backend;  ///< Backend that owns the prepared matrix
	PvdaGgswParams params;       ///< Layout
	PvdaMatPrep* mat;            ///< One matrix row per GGSW row
} PvdaGgswPrep;

/**
 * @brief Allocates a zero GGSW ciphertext.
 * @return NULL if params is not a valid layout, params->row.nn differs from the ring dimension of be, or the
 * allocation fails.
 */
PvdaGgsw* pvda_ggsw_new(const PvdaBackend* be, const PvdaGgswParams* params);

/** @brief Frees a ciphertext, before its backend is freed. Accepts NULL. */
void pvda_ggsw_free(PvdaGgsw* a);

/**
 * @brief GLWE view of the row of a for polynomial j (0 <= j <= in.k) and limb i of the decomposition. An empty view
 * (NULL ptr) if that row does not exist.
 */
PvdaGlweView pvda_ggsw_get_row(const PvdaGgsw* a, uint64_t j, uint64_t i);

/** @brief res = GGSW encryption of m under sk (see PvdaGgswParams). */
int pvda_ggsw_encrypt(const PvdaBackend* be, PvdaRng* rng, PvdaGgsw* res, const PvdaGlweSkPrep* sk, const PvdaZnx* m,
                      const PvdaNoise* noise);

/** @brief res = a + b, row by row, without normalization. */
int pvda_ggsw_add(const PvdaBackend* be, PvdaGgsw* res, const PvdaGgsw* a, const PvdaGgsw* b);

/** @brief res = a, each row normalized. */
int pvda_ggsw_normalize(const PvdaBackend* be, PvdaGgsw* res, const PvdaGgsw* a);

/** @brief res = a · u, every row multiplied by the prepared polynomial u. */
int pvda_ggsw_mul_poly(const PvdaBackend* be, PvdaGgsw* res, const PvdaGgsw* a, const PvdaZnxPrep* u);

/**
 * @brief Allocates a prepared GGSW ciphertext.
 * @return NULL if params is not a valid layout, params->row.nn differs from the ring dimension of be, or the
 * allocation fails.
 */
PvdaGgswPrep* pvda_ggsw_prep_new(const PvdaBackend* be, const PvdaGgswParams* params);

/** @brief Frees a prepared ciphertext, before its backend is freed. Accepts NULL. */
void pvda_ggsw_prep_free(PvdaGgswPrep* a);

/** @brief res = a, prepared. */
int pvda_ggsw_prepare(const PvdaBackend* be, PvdaGgswPrep* res, const PvdaGgsw* a);

/**
 * @brief res = a ⊡ b, the external product of a GLWE of layout b->params.in (fewer limbs read as zero) by a prepared
 * GGSW, in the coefficient domain. res has the layout b->params.row.
 */
int pvda_glwe_external_product(const PvdaBackend* be, const PvdaGlweView* res, const PvdaGlweView* a,
                               const PvdaGgswPrep* b);

/** @brief res = a ⊡ b, as pvda_glwe_external_product, with the result in the DFT domain. */
int pvda_glwe_external_product_to_dft(const PvdaBackend* be, PvdaGlweDft* res, const PvdaGlweView* a,
                                      const PvdaGgswPrep* b);

#ifdef __cplusplus
}
#endif

#endif
