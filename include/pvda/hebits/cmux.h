#ifndef PVDA_HEBITS_CMUX_H
#define PVDA_HEBITS_CMUX_H

/**
 * @file cmux.h
 * @brief Selection of a GLWE ciphertext by encrypted bits.
 */

#include <stdint.h>

#include "pvda/adapter/backend.h"
#include "pvda/common/api.h"
#include "pvda/ggsw/ggsw.h"
#include "pvda/glwe/glwe.h"

#ifdef __cplusplus
extern "C" {
#endif

/**
 * @brief res = sel ⊡ (b - a) + a: an encryption of the message of a if sel encrypts 0, of b if sel encrypts 1.
 *
 * a, b, res and both layouts of sel have the same ring dimension, number of mask polynomials and base. res can be a or
 * b. The result is not normalized.
 *
 * @param normalize Non-zero to normalize b - a before the product, which lowers the noise when the limbs of a and b
 *                  are normalized
 */
PVDA_API int pvda_hebits_cmux(const PvdaBackend* be, const PvdaGlweView* res, const PvdaGlweView* a,
                              const PvdaGlweView* b, const PvdaGgswPrep* sel, int normalize);

/**
 * @brief res = an encryption of the message of a[s], for s = sum_j s_j · 2^j and sel[j] an encryption of the bit s_j.
 *
 * The inputs are combined two by two with n - 1 CMuxes, whose results are normalized. When the number of ciphertexts
 * of a level is odd, the last one goes to the next level unchanged: an index s >= n selects another input.
 *
 * @param a      n ciphertexts
 * @param n      The number of ciphertexts, at least 1
 * @param sel    nb_sel encrypted bits, least significant first. Only the first ceil(log2(n)) are used
 * @param nb_sel At least ceil(log2(n))
 *
 * Allocates at most ceil(log2(n)) temporary ciphertexts of the layout of res, besides those of one CMux at a time.
 * res can be one of the inputs.
 */
PVDA_API int pvda_hebits_cmux_tree(const PvdaBackend* be, const PvdaGlweView* res, const PvdaGlweView* a, uint64_t n,
                                   const PvdaGgswPrep* const* sel, uint64_t nb_sel);

#ifdef __cplusplus
}
#endif

#endif
