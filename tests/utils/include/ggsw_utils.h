#ifndef PVDA_TESTS_GGSW_UTILS_H
#define PVDA_TESTS_GGSW_UTILS_H

#include <stdint.h>

#include "pvda/adapter/backend.h"
#include "pvda/ggsw/gadget.h"
#include "pvda/ggsw/ggsw.h"
#include "pvda/ggsw/params.h"
#include "pvda/glwe/params.h"
#include "pvda/glwe/sk.h"

/**
 * @brief Asserts that every row of ggsw decrypts under sk to its expected phase for the message expected, within
 * max_err and critical_err as in pvda_assert_polynomial_distance.
 */
void check_ggsw(const PvdaBackend* module, const PvdaGgsw* ggsw, const PvdaGlweSkPrep* sk, const PvdaZnx* expected,
                double max_err, double critical_err);

/**
 * @brief Asserts that every row of gadget decrypts under sk to its expected phase for the message expected, within
 * max_err and critical_err as in pvda_assert_polynomial_distance.
 */
void check_gadget(const PvdaBackend* module, const PvdaGadget* gadget, const PvdaGlweSkPrep* sk,
                  const PvdaZnx* expected, double max_err, double critical_err);

/**
 * @brief Rough number of noiseless bits after a gadget product of a GLWE of layout params_glwe, from the precision of
 * the inputs only.
 */
int64_t info_bits_half_prod(const PvdaGlweParams* params_glwe, const PvdaGadgetParams* params_gadget);

#endif
