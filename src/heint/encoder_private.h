#ifndef PVDA_HEINT_ENCODER_PRIVATE_H
#define PVDA_HEINT_ENCODER_PRIVATE_H

#include <stdint.h>

#include "pvda/heint/encoder.h"

/**
 * @brief Finds a primitive 2N-th root of unity modulo t.
 *
 * The root is the first g = c^((t - 1) / 2N), for c = 2, 3, ..., such that g^N = -1 mod t.
 *
 * @pre nn is a power of two, t < 2^32
 *
 * @return The root, or 0 if nn is 0, if 2N does not divide t - 1, or if no candidate gives a root.
 */
uint64_t pvdai_ntt_get_root(uint64_t nn, uint64_t t);

/** @brief res = the N coefficients in [0, t) of the polynomial with the given slots. res may be slots. */
int pvdai_heint_slots_to_coef(const PvdaHeintEncoder* encoder, uint64_t* res, const uint64_t* slots);

/** @brief slots = the N slots in [0, t) of the polynomial with the N coefficients a. slots may be a. */
int pvdai_heint_coef_to_slots(const PvdaHeintEncoder* encoder, uint64_t* slots, const uint64_t* a);

#endif
