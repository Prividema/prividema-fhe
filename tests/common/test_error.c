#include <stdlib.h>

#include "common/error_internal.h"
#include "pvda_test.h"

// Tests of the error-handling macros: each one must jump to cleanup exactly when the condition fails, and fall
// through otherwise. PVDA_TRY passes the callee's status through.

/** @brief The macros are single statements: they can be used before an else without braces. */
static PvdaStatus macro_before_else(int value)
{
	PvdaStatus status = PVDA_STATUS_OK;
	if (value > 0)
		PVDA_TRY(value > 10 ? PVDA_STATUS_OK : PVDA_STATUS_BACKEND);
	else
		status = PVDA_STATUS_RNG;
cleanup:
	return status;
}

PVDA_TEST(error_macros, single_statement)
{
	PVDA_ASSERT(PVDA_EQ(int, macro_before_else(20), PVDA_STATUS_OK));
	PVDA_ASSERT(PVDA_EQ(int, macro_before_else(5), PVDA_STATUS_BACKEND));
	PVDA_ASSERT(PVDA_EQ(int, macro_before_else(-1), PVDA_STATUS_RNG));
}

static PvdaStatus try_status(PvdaStatus callee, int* reached_after)
{
	PvdaStatus status = PVDA_STATUS_OK;
	*reached_after    = 0;
	PVDA_TRY(callee);
	*reached_after = 1;
cleanup:
	return status;
}

static PvdaStatus try_alloc(void* ptr)
{
	PvdaStatus status = PVDA_STATUS_OK;
	PVDA_TRY_ALLOC(ptr);
cleanup:
	return status;
}

static PvdaStatus fail_if(int condition)
{
	PvdaStatus status = PVDA_STATUS_OK;
	if (condition) PVDA_FAIL(PVDA_STATUS_INVALID_ARGUMENT, "condition %d", condition);
cleanup:
	return status;
}

PVDA_TEST(error_macros, try_passes_the_status_through)
{
	int reached;
	PVDA_ASSERT(PVDA_EQ(int, try_status(PVDA_STATUS_SIZE_MISMATCH, &reached), PVDA_STATUS_SIZE_MISMATCH));
	PVDA_ASSERT(PVDA_EQ(int, reached, 0));
	PVDA_ASSERT(PVDA_EQ(int, try_status(PVDA_STATUS_OK, &reached), PVDA_STATUS_OK));
	PVDA_ASSERT(PVDA_EQ(int, reached, 1));
}

PVDA_TEST(error_macros, try_alloc_and_fail)
{
	int x = 0;
	PVDA_ASSERT(PVDA_EQ(int, try_alloc(NULL), PVDA_STATUS_ALLOC));
	PVDA_ASSERT(PVDA_EQ(int, try_alloc(&x), PVDA_STATUS_OK));
	PVDA_ASSERT(PVDA_EQ(int, fail_if(1), PVDA_STATUS_INVALID_ARGUMENT));
	PVDA_ASSERT(PVDA_EQ(int, fail_if(0), PVDA_STATUS_OK));
}
