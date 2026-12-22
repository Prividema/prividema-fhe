#ifndef PVDA_TESTS_ALLOC_FAULTS_H
#define PVDA_TESTS_ALLOC_FAULTS_H

/**
 * @file alloc_faults.h
 *
 * @brief Makes a chosen allocation of the library fail, and counts its live allocations.
 *
 * Covers the memory that the library allocates, objects of the backend included. The tables that spqlios allocates for a
 * backend are not covered.
 */

/** @brief Makes the n-th allocation from now fail, or none if n is 0. */
void pvda_test_alloc_fail_at(int n);

/** @brief 1 if the chosen allocation was reached since pvda_test_alloc_fail_at, 0 otherwise. */
int pvda_test_alloc_has_failed(void);

/** @brief Allocations since pvda_test_alloc_fail_at. */
int pvda_test_alloc_get_count(void);

/** @brief Allocations not freed yet. */
int pvda_test_alloc_get_live(void);

#endif
