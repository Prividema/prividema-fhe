#ifndef PVDA_HEFP_ENCODER_H
#define PVDA_HEFP_ENCODER_H

/**
 * @file encoder.h
 * @brief Encoding of vectors of complex numbers into polynomials, with slot-wise addition and product.
 */

#include <stdint.h>

#include "pvda/adapter/backend.h"
#include "pvda/common/api.h"
#include "pvda/common/complex.h"
#include "pvda/types/poly.h"

#ifdef __cplusplus
extern "C" {
#endif

/** @brief The precomputed tables for a ring dimension N. Read-only once created. */
typedef struct pvda_hefp_encoder PvdaHefpEncoder;

/**
 * @brief Creates an encoder for up to N/2 slots.
 *
 * @param nn The ring dimension N, a power of two, at least 2
 *
 * @return NULL if nn is invalid or the allocation fails.
 */
PVDA_API PvdaHefpEncoder* pvda_hefp_encoder_new(uint64_t nn);

/** @brief Frees an encoder. Accepts NULL. */
PVDA_API void pvda_hefp_encoder_free(PvdaHefpEncoder* a);

/**
 * @brief res = 2^log2_scale · p mod 1, for the real polynomial p whose slots are the given values.
 *
 * With n slots, p is a polynomial in X^(N/2n), and slot j is p(exp(i · pi · 5^j / N)).
 *
 * @param slots      nb_slots complex numbers
 * @param nb_slots   A power of two, at most N/2
 * @param log2_scale Negative to leave room above the message: a coefficient outside of [-1/2, 1/2) once scaled wraps
 *                   around. At most 2^30 in absolute value
 */
PVDA_API int pvda_hefp_encode(const PvdaBackend* be, const PvdaBivView* res, const PvdaHefpEncoder* encoder,
                              const PvdaComplex* slots, uint64_t nb_slots, int64_t log2_scale);

/**
 * @brief Inverse of pvda_hefp_encode, for the same nb_slots and log2_scale.
 *
 * The coefficients of a that an encoding of nb_slots values leaves at zero are ignored.
 */
PVDA_API int pvda_hefp_decode(const PvdaBackend* be, PvdaComplex* slots, const PvdaHefpEncoder* encoder,
                              const PvdaBivView* a, uint64_t nb_slots, int64_t log2_scale);

#ifdef __cplusplus
}
#endif

#endif
