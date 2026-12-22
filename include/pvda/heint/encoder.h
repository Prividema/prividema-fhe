#ifndef PVDA_HEINT_ENCODER_H
#define PVDA_HEINT_ENCODER_H

/**
 * @file encoder.h
 * @brief Encoding of vectors of integers modulo t into polynomials, with slot-wise addition and product.
 */

#include <stdint.h>

#include "pvda/adapter/backend.h"
#include "pvda/common/api.h"
#include "pvda/types/poly.h"

#ifdef __cplusplus
extern "C" {
#endif

/** @brief The precomputed tables for a ring dimension N and a modulus t. Read-only once created. */
typedef struct pvda_heint_encoder PvdaHeintEncoder;

/**
 * @brief Creates an encoder for N slots in Z_t.
 *
 * @param nn The ring dimension N, a power of two, at least 2
 * @param t  The plaintext modulus, a prime with t = 1 mod 2N and t <= 2^31
 *
 * @return NULL if nn or t is invalid, or if the allocation fails.
 */
PVDA_API PvdaHeintEncoder* pvda_heint_encoder_new(uint64_t nn, uint64_t t);

/** @brief Frees an encoder. Accepts NULL. */
PVDA_API void pvda_heint_encoder_free(PvdaHeintEncoder* a);

/**
 * @brief res = p / t, for the polynomial p modulo t whose slots are the given values.
 *
 * With z a primitive 2N-th root of unity modulo t, slot j < N/2 is p(z^(5^j)) and slot j + N/2 is p(z^(-5^j)).
 *
 * @param res   Of more than log2(2t) bits, nb_limbs · log2_base
 * @param slots N integers in [0, t)
 * @retval PVDA_STATUS_INVALID_ARGUMENT if res has too few limbs.
 */
PVDA_API int pvda_heint_encode(const PvdaBackend* be, const PvdaBivView* res, const PvdaHeintEncoder* encoder,
                               const uint64_t* slots);

/**
 * @brief Inverse of pvda_heint_encode, with t · a rounded to the nearest integers.
 *
 * @param slots The N decoded integers, in [0, t)
 */
PVDA_API int pvda_heint_decode(const PvdaBackend* be, uint64_t* slots, const PvdaHeintEncoder* encoder,
                               const PvdaBivView* a);

#ifdef __cplusplus
}
#endif

#endif
