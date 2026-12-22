#ifndef PVDA_TESTS_MEMORY_SPY_H
#define PVDA_TESTS_MEMORY_SPY_H

#include "pvda/adapter/backend.h"

/**
 * @file memory_spy.h
 *
 * @brief Checks the memory that a backend frees, to test that key-derived data is wiped.
 *
 * One backend at a time can be watched. The backend must keep its memory in host memory, with DFT and prepared
 * polynomials of nn doubles.
 */

/** @brief Number of blocks freed since the last pvda_test_spy_reset. */
typedef struct
{
	int wiped;    ///< Only zeros when freed
	int unwiped;  ///< Anything else
} PvdaTestSpyCount;

/** @brief Kinds of memory a backend allocates. */
typedef enum {
	PVDA_TEST_SPY_BIV,   ///< Bivariate coefficients
	PVDA_TEST_SPY_DFT,   ///< Univariate and bivariate DFT polynomials
	PVDA_TEST_SPY_PREP,  ///< Prepared univariate polynomials
	PVDA_TEST_SPY_NB_KINDS
} PvdaTestSpyKind;

/** @brief Watches the memory allocated by be from now on. */
void pvda_test_spy_watch(PvdaBackend* be);

/** @brief Sets the counts to 0. */
void pvda_test_spy_reset(void);

PvdaTestSpyCount pvda_test_spy_get(PvdaTestSpyKind kind);

#endif
