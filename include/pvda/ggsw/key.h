#ifndef PVDA_GGSW_KEY_H
#define PVDA_GGSW_KEY_H

/**
 * @file key.h
 * @brief Keyswitching keys, automorphism keys and the GGSW keys that turn gadgets into GGSW ciphertexts.
 *
 * An output may be the same object as an input.
 */

#include <stdint.h>

#include "pvda/adapter/backend.h"
#include "pvda/adapter/rng.h"
#include "pvda/common/api.h"
#include "pvda/ggsw/gadget.h"
#include "pvda/ggsw/ggsw.h"
#include "pvda/ggsw/params.h"
#include "pvda/glwe/glwe.h"
#include "pvda/glwe/sk.h"
#include "pvda/poly/sample.h"

#ifdef __cplusplus
extern "C" {
#endif

/** @brief A keyswitching key: k prepared gadgets, gadget i encrypting polynomial i of the old key. */
typedef struct pvda_ksk
{
	const PvdaBackend* backend;  ///< Backend that owns the gadgets
	PvdaGadgetParams params;     ///< Layout of each gadget, params.row being the layout after the switch
	uint64_t k;                  ///< Number of gadgets, params.row.k
	PvdaGadgetPrep** gadgets;    ///< The k prepared gadgets
} PvdaKsk;

/**
 * @brief Allocates a keyswitching key of params->row.k gadgets.
 * @return NULL if params is not a valid layout, params->row.nn differs from the ring dimension of be, or the
 * allocation fails.
 */
PVDA_API PvdaKsk* pvda_ksk_new(const PvdaBackend* be, const PvdaGadgetParams* params);

/** @brief Frees a keyswitching key, before its backend is freed. Accepts NULL. */
PVDA_API void pvda_ksk_free(PvdaKsk* a);

/**
 * @brief res = keyswitching key from old_sk to new_sk.
 * @retval PVDA_STATUS_SIZE_MISMATCH unless both keys have the nn and k of res->params.row.
 */
PVDA_API int pvda_ksk_keygen(const PvdaBackend* be, PvdaRng* rng, PvdaKsk* res, const PvdaGlweSkPrep* new_sk,
                             const PvdaGlweSkPrep* old_sk, const PvdaNoise* noise);

/**
 * @brief res = a switched to the new key of ksk. res has the layout ksk->params.row and may be a.
 *
 * The noise of the result grows with the limbs of a, which should be normalized. The result is not normalized.
 * @retval PVDA_STATUS_INVALID_ARGUMENT if a and res have different bases.
 */
PVDA_API int pvda_glwe_keyswitch(const PvdaBackend* be, const PvdaGlweView* res, const PvdaGlweView* a,
                                 const PvdaKsk* ksk);

/**
 * @brief An automorphism key for auto_p: X -> X^p. Gadget i of ksk encrypts -auto_p(s_i) under sk, as used by
 * pvda_glwe_automorphism.
 */
typedef struct pvda_autokey
{
	int64_t p;     ///< The automorphism, odd, or 0 before key generation
	PvdaKsk* ksk;  ///< Keyswitching key of the automorphism
} PvdaAutokey;

/**
 * @brief Allocates an automorphism key, p = 0 until it is generated.
 * @return NULL if params is not a valid layout, params->row.nn differs from the ring dimension of be, or the
 * allocation fails.
 */
PVDA_API PvdaAutokey* pvda_autokey_new(const PvdaBackend* be, const PvdaGadgetParams* params);

/** @brief Frees an automorphism key, before its backend is freed. Accepts NULL. */
PVDA_API void pvda_autokey_free(PvdaAutokey* a);

/**
 * @brief res = automorphism key of X -> X^p for sk.
 * @retval PVDA_STATUS_INVALID_ARGUMENT if p is even.
 * @retval PVDA_STATUS_SIZE_MISMATCH unless sk has the nn and k of the key layout.
 */
PVDA_API int pvda_autokey_keygen(const PvdaBackend* be, PvdaRng* rng, PvdaAutokey* res, const PvdaGlweSkPrep* sk,
                                 int64_t p, const PvdaNoise* noise);

/**
 * @brief res = auto_p(a), a GLWE of auto_p of the message of a under the same key. res has the layout of the key and
 * may be a.
 *
 * The noise of the result grows with the limbs of a, which should be normalized. The result is not normalized.
 * @retval PVDA_STATUS_INVALID_ARGUMENT if a and res have different bases.
 */
PVDA_API int pvda_glwe_automorphism(const PvdaBackend* be, const PvdaGlweView* res, const PvdaGlweView* a,
                                    const PvdaAutokey* key);

/** @brief Automorphism keys indexed by p, owned by the set. */
typedef struct pvda_autokey_set
{
	uint64_t size;       ///< Keys for p < size
	PvdaAutokey** keys;  ///< keys[p], or NULL
} PvdaAutokeySet;

/** @brief Allocates an empty set for p < size. @return NULL on failure. */
PVDA_API PvdaAutokeySet* pvda_autokey_set_new(uint64_t size);

/** @brief Frees a set and the keys it holds, before their backend is freed. Accepts NULL. */
PVDA_API void pvda_autokey_set_free(PvdaAutokeySet* a);

/**
 * @brief Adds key to set at index key->p, freeing another key already there. The set then owns key. A key of the set
 * regenerated with another p is found by pvda_autokey_set_get only once added again.
 * @retval PVDA_STATUS_INVALID_ARGUMENT if key->p is not in [1, size): the set no longer holds key and the caller keeps
 * it.
 */
PVDA_API int pvda_autokey_set_add(PvdaAutokeySet* set, PvdaAutokey* key);

/** @brief The key of set for p, or NULL if there is none. */
PVDA_API const PvdaAutokey* pvda_autokey_set_get(const PvdaAutokeySet* set, int64_t p);

/** @brief GGSW encryptions of -s_j for each polynomial j of a key, used by pvda_ggsw_expand. */
typedef struct pvda_ggsw_ksk
{
	const PvdaBackend* backend;  ///< Backend that owns the ciphertexts
	PvdaGgswParams params;       ///< Layout of each GGSW
	uint64_t k;                  ///< Number of ciphertexts, params.in.k
	PvdaGgswPrep** ggsws;        ///< The k prepared GGSW ciphertexts
} PvdaGgswKsk;

/**
 * @brief Allocates params->in.k prepared GGSW ciphertexts.
 * @return NULL if params is not a valid layout, params->row.nn differs from the ring dimension of be, or the
 * allocation fails.
 */
PVDA_API PvdaGgswKsk* pvda_ggsw_ksk_new(const PvdaBackend* be, const PvdaGgswParams* params);

/** @brief Frees the ciphertexts, before their backend is freed. Accepts NULL. */
PVDA_API void pvda_ggsw_ksk_free(PvdaGgswKsk* a);

/**
 * @brief res = GGSW encryptions of -s_j under sk, for j < res->k.
 * @retval PVDA_STATUS_SIZE_MISMATCH unless sk has the nn and k of res->params.row.
 */
PVDA_API int pvda_ggsw_ksk_keygen(const PvdaBackend* be, PvdaRng* rng, PvdaGgswKsk* res, const PvdaGlweSkPrep* sk,
                                  const PvdaNoise* noise);

#ifdef __cplusplus
}
#endif

#endif
