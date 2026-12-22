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
 * res should have at least the limbs of the rows of sel (sel->params.row): with fewer, the last ones of the product are
 * dropped before normalization, with their carries, and most of the precision can be lost.
 *
 * @param normalize Non-zero to normalize b - a, with all its limbs, before the product. It lowers the noise of the
 *                  digits, and when sel drops limbs, b - a is rounded once (see pvda_biv_normalize) instead of
 *                  a and b separately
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
 * res can be one of the inputs, and should have at least the limbs of the rows of sel (see pvda_hebits_cmux).
 */
PVDA_API int pvda_hebits_cmux_tree(const PvdaBackend* be, const PvdaGlweView* res, const PvdaGlweView* a, uint64_t n,
                                   const PvdaGgswPrep* const* sel, uint64_t nb_sel);

#ifdef __cplusplus
}
#endif

#endif
