#ifndef PVDA_TEST_HEFP_UTILS_H
#define PVDA_TEST_HEFP_UTILS_H

#include "pvda/common/complex.h"
#include "pvda/types/poly.h"

/** @brief res = the polynomial whose N/2 slots are given, computed from the definition of the encoding. */
void pvda_test_hefp_slots_to_rnx(PvdaRnx* res, const PvdaComplex* slots);

/** @brief Slot j of a: a(exp(i pi 5^j / N)), evaluated with Horner's method. */
PvdaComplex pvda_test_hefp_get_slot(const PvdaRnx* a, uint64_t j);

/** @brief The N/2 slots of a. */
void pvda_test_hefp_rnx_to_slots(PvdaComplex* slots, const PvdaRnx* a);

#endif
