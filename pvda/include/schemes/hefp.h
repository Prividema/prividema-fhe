#ifndef HEFP_H
#define HEFP_H

#include <stdint.h>

#include "pvda/adapter/backend.h"
#include "pvda/common/complex.h"
#include "pvda/glwe/params.h"
#include "pvda/poly/biv.h"
#include "pvda/poly/univ.h"

/**
 * @brief Encodes "n_slots" complex numbers using scale 2^-scale_bits from its slots representation to a
 * coefficient representation.
 *
 * @param module The computation backend
 * @param params_glwe The PvdaGlweParams
 * @param out    The output bivariate polynomial
 * @param n_slots The number of elements to encode. Should be a power of 2 and at most N/2.
 * @param scale_bits The scale factor \Delta is 2^-scale_bits
 * @param in A vector of n_slots complex values
 *
 * @retval 0 if it succeeds
 * @retval -1 if a memory allocation fails
 *
 */
int hefp_encode(const PvdaBackend* module, const PvdaGlweParams* params_glwe, const PvdaBivView* out, uint64_t n_slots,
                int64_t scale_bits, PvdaComplex* in);

/**
 * @brief Decodes a bivariate polynomial encoding HEFixedPoint n_slots slots back into the n_slots complex values
 *
 * @param module The computation backend
 * @param params_glwe The PvdaGlweParams
 * @param out    The output n_slots-length vector of complex values
 * @param n_slots The number of elements encoded. Should be a power of 2 and at most N/2.
 * @param scale_bits The scale factor \Delta is 2^-scale_bits
 * @param in A bivariate polynomial encoding some HEFixedPoint numbers
 *
 * @retval 0 if it succeeds
 * @retval -1 if a memory allocation fails
 *
 */
int hefp_decode(const PvdaBackend* module, const PvdaGlweParams* params_glwe, PvdaComplex* out, uint64_t n_slots,
                int64_t scale_bits, const PvdaBivView* in);
#endif
