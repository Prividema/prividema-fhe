#ifndef PVDA_TESTS_FAULT_INJECTION_H
#define PVDA_TESTS_FAULT_INJECTION_H

#include "pvda/adapter/backend.h"

/**
 * @file fault_injection.h
 *
 * @brief Makes an adapter function of a backend fail, to test the error paths of its callers.
 *
 * One backend at a time can have a failing function.
 */

/**
 * @brief Makes pvdai_mat_coef_to_prep fail on its fail_at-th call on this backend, and counts its calls from 0.
 *
 * With fail_at <= 0, the calls are only counted.
 */
void pvda_test_fault_mat_prep(PvdaBackend* module, int fail_at);

/** @brief Calls to pvdai_mat_coef_to_prep since the last pvda_test_fault_mat_prep. */
int pvda_test_fault_calls(void);

/** @brief Restores the function made to fail. */
void pvda_test_fault_clear(PvdaBackend* module);

#endif
