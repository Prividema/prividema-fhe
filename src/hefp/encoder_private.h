#ifndef PVDA_HEFP_ENCODER_PRIVATE_H
#define PVDA_HEFP_ENCODER_PRIVATE_H

#include <stdint.h>

#include "pvda/common/complex.h"
#include "pvda/hefp/encoder.h"
#include "pvda/types/poly.h"

#ifdef __cplusplus
extern "C" {
#endif

/** @brief res = the polynomial with the given slots, unscaled (see pvda_hefp_encode). */
int pvdai_hefp_slots_to_rnx(const PvdaHefpEncoder* encoder, PvdaRnx* res, const PvdaComplex* slots, uint64_t nb_slots);

/** @brief slots = the slots of a, a polynomial in X^(N/2n) for n slots. The other coefficients are ignored. */
int pvdai_hefp_rnx_to_slots(const PvdaHefpEncoder* encoder, PvdaComplex* slots, const PvdaRnx* a, uint64_t nb_slots);

#ifdef __cplusplus
}
#endif

#endif
