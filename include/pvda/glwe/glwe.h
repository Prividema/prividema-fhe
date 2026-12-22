#ifndef PVDA_GLWE_GLWE_H
#define PVDA_GLWE_GLWE_H

/**
 * @file glwe.h
 * @brief GLWE ciphertexts in the coefficient domain: allocation, arithmetic, encryption and decryption.
 *
 * An output may be the same object as an input.
 */

#include <stdint.h>

#include "pvda/adapter/backend.h"
#include "pvda/adapter/rng.h"
#include "pvda/common/api.h"
#include "pvda/glwe/params.h"
#include "pvda/glwe/sk.h"
#include "pvda/poly/sample.h"
#include "pvda/types/poly.h"

#ifdef __cplusplus
extern "C" {
#endif

/**
 * @brief A GLWE ciphertext over memory owned by something else, laid out as params describes. Never freed.
 *
 * A view with fewer limbs than the memory it covers uses the first limbs of each polynomial.
 */
typedef struct pvda_glwe_view
{
	const PvdaBackend* backend;  ///< Backend that owns the memory
	PvdaGlweParams params;       ///< Layout
	int64_t* ptr;                ///< First coefficient
} PvdaGlweView;

/** @brief A GLWE ciphertext that owns its memory, passed to operations as &ct->v. */
typedef struct pvda_glwe
{
	PvdaGlweView v;
} PvdaGlwe;

/**
 * @brief Allocates a zero ciphertext with the layout params, in the memory of be.
 * @return NULL if params is not a layout of pvda_glwe_params_init, params->nn differs from the ring dimension of be,
 * or the allocation fails.
 */
PVDA_API PvdaGlwe* pvda_glwe_new(const PvdaBackend* be, const PvdaGlweParams* params);

/** @brief Frees a ciphertext, before its backend is freed. Accepts NULL. */
PVDA_API void pvda_glwe_free(PvdaGlwe* a);

/** @brief Bivariate view of polynomial j of a, the body for j = k. An empty view (NULL ptr) if j > k. */
PVDA_API PvdaBivView pvda_glwe_get_poly(const PvdaGlweView* a, uint64_t j);

/** @brief Bivariate view of all the limbs of a, in memory order. */
PVDA_API PvdaBivView pvda_glwe_get_biv(const PvdaGlweView* a);

/** @brief res = a. a can belong to another backend of the same ring dimension. */
PVDA_API int pvda_glwe_copy(const PvdaBackend* be, const PvdaGlweView* res, const PvdaGlweView* a);

/** @brief Sets every coefficient of res to 0. */
PVDA_API int pvda_glwe_zero(const PvdaBackend* be, const PvdaGlweView* res);

/** @brief res = a + b, limb by limb. */
PVDA_API int pvda_glwe_add(const PvdaBackend* be, const PvdaGlweView* res, const PvdaGlweView* a,
                           const PvdaGlweView* b);

/** @brief res = a - b, limb by limb. */
PVDA_API int pvda_glwe_sub(const PvdaBackend* be, const PvdaGlweView* res, const PvdaGlweView* a,
                           const PvdaGlweView* b);

/** @brief res = -a, limb by limb. */
PVDA_API int pvda_glwe_neg(const PvdaBackend* be, const PvdaGlweView* res, const PvdaGlweView* a);

/** @brief res = a with every polynomial normalized (see pvda_biv_normalize). */
PVDA_API int pvda_glwe_normalize(const PvdaBackend* be, const PvdaGlweView* res, const PvdaGlweView* a);

/** @brief res = u · a, limb by limb, for a prepared polynomial u. */
PVDA_API int pvda_glwe_mul_poly(const PvdaBackend* be, const PvdaGlweView* res, const PvdaGlweView* a,
                                const PvdaZnxPrep* u);

/**
 * @brief res = (a, sum_j a_j · s_j + m + e), with a uniform mask a, the key s and e drawn from noise.
 *
 * m is in base 2^log2_base. Its limbs beyond nb_limbs_mask are ignored, and the noise is scaled to the precision of
 * nb_limbs_mask limbs. m can be the body of res, and must not overlap its mask.
 */
PVDA_API int pvda_glwe_encrypt(const PvdaBackend* be, PvdaRng* rng, const PvdaGlweView* res, const PvdaGlweSkPrep* sk,
                               const PvdaBivView* m, const PvdaNoise* noise);

/**
 * @brief res = b - sum_j a_j · s_j, normalized, for a = (a_0, ..., a_{k-1}, b).
 *
 * res holds the message and the noise, which reveals information on the key: pvda_biv_zero erases it.
 */
PVDA_API int pvda_glwe_decrypt(const PvdaBackend* be, const PvdaBivView* res, const PvdaGlweSkPrep* sk,
                               const PvdaGlweView* a);

#ifdef __cplusplus
}
#endif

#endif
