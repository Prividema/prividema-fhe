#ifndef PVDA_GGSW_EXPAND_H
#define PVDA_GGSW_EXPAND_H

/**
 * @file expand.h
 * @brief Homomorphic trace and expansion of packed GLWE ciphertexts into GLWE, gadget and GGSW ciphertexts.
 *
 * The input may be the same object as an output. The outputs of an expansion must be distinct.
 *
 * The automorphism keys of X -> X^(N/2^t + 1) for 2^t < n must be in keys, N being the ring dimension.
 */

#include <stdint.h>

#include "pvda/adapter/backend.h"
#include "pvda/common/api.h"
#include "pvda/ggsw/gadget.h"
#include "pvda/ggsw/ggsw.h"
#include "pvda/ggsw/key.h"
#include "pvda/glwe/glwe.h"

#ifdef __cplusplus
extern "C" {
#endif

/**
 * @brief res = GLWE(2^ceil(log2(n)) * m_pos) for a = GLWE(m_0 + m_1 X + ... + m_(n-1) X^(n-1)). res has the layout
 * of a.
 */
PVDA_API int pvda_glwe_trace(const PvdaBackend* be, const PvdaGlweView* res, const PvdaGlweView* a, uint64_t n,
                             uint64_t pos, const PvdaAutokeySet* keys);

/**
 * @brief res[r] = GLWE(2^ceil(log2(n)) * m_r) for r < n and a = GLWE(m_0 + m_1 X + ... + m_(n-1) X^(n-1)). Every
 * res[r] has the nn, k and base of a, and may have fewer limbs.
 */
PVDA_API int pvda_glwe_expand(const PvdaBackend* be, const PvdaGlweView* res, uint64_t n, const PvdaGlweView* a,
                              const PvdaAutokeySet* keys);

/**
 * @brief res[r] = gadget r packed in a by pvda_gadget_encrypt_packed, for r < n. Every res[r] has the layout given to
 * the packing (the same log2_base and nb_limbs), whose rows may have fewer limbs than a.
 */
PVDA_API int pvda_gadget_expand(const PvdaBackend* be, PvdaGadget* const* res, uint64_t n, const PvdaGlweView* a,
                                const PvdaAutokeySet* keys);

/**
 * @brief res = the n gadgets packed in a, one after the other, prepared as one gadget of n * l rows (l rows each).
 *
 * A gadget product with res sums the n gadget products of l limbs each.
 * @retval PVDA_STATUS_INVALID_ARGUMENT if res->params.nb_limbs is not a multiple of n.
 */
PVDA_API int pvda_gadget_prep_expand(const PvdaBackend* be, PvdaGadgetPrep* res, uint64_t n, const PvdaGlweView* a,
                                     const PvdaAutokeySet* keys);

/**
 * @brief res[r] = the GGSW of gadget r packed in a, for r < n, using ksk to compute the rows of the mask.
 *
 * Every res[r] needs res[r]->params.in.nb_limbs_mask = nb_limbs_body = l and res[r]->params.in.log2_base equal to the
 * nb_limbs and log2_base of the packing. ksk needs ksk->params.in and ksk->params.row of the shape (nn, k and base)
 * of res[r]->params.row.
 */
PVDA_API int pvda_ggsw_expand(const PvdaBackend* be, PvdaGgsw* const* res, uint64_t n, const PvdaGlweView* a,
                              const PvdaAutokeySet* keys, const PvdaGgswKsk* ksk);

/** @brief res[r] = the GGSW of gadget r packed in a, prepared, for r < n. See pvda_ggsw_expand. */
PVDA_API int pvda_ggsw_prep_expand(const PvdaBackend* be, PvdaGgswPrep* const* res, uint64_t n, const PvdaGlweView* a,
                                   const PvdaAutokeySet* keys, const PvdaGgswKsk* ksk);

#ifdef __cplusplus
}
#endif

#endif
