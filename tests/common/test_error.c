#include <stdlib.h>

#include "common/error_internal.h"
#include "pvda_test.h"

// Tests of the error-handling macros: each one must jump to its label exactly when the condition fails, and fall
// through otherwise. PVDA_TRY passes the callee's status through.

static int check_alloc(void* ptr, int* reached_after)
{
	*reached_after = 0;
	CHECK_ALLOC(ptr, "test allocation");
	*reached_after = 1;
	return 0;
cleanup:
	return -1;
}

static int check_alloc_label(void* ptr)
{
	CHECK_ALLOC_LABEL(ptr, "test allocation", failed);
	return 0;
failed:
	return -1;
}

static int check_call(int value, int* reached_after)
{
	*reached_after = 0;
	CHECK_CALL(value, "test call");
	*reached_after = 1;
	return 0;
cleanup:
	return -1;
}

static int check_call_label(int value)
{
	CHECK_CALL_LABEL(value, "test call", failed);
	return 0;
failed:
	return -1;
}

static int raise_error(int raise)
{
	if (raise) RAISE_ERROR("raised");
	return 0;
cleanup:
	return -1;
}

static int raise_error_label(int raise)
{
	if (raise) RAISE_ERROR_LABEL("raised", failed);
	return 0;
failed:
	return -1;
}

/** @brief The macros are single statements: they can be used before an else without braces. */
static int macro_before_else(int value)
{
	int r = 0;
	if (value > 0)
		CHECK_CALL(value - 10, "negative in branch");
	else
		r = 2;
	return r;
cleanup:
	return -1;
}

PVDA_TEST(error_macros, check_alloc)
{
	int x = 0, reached;
	PVDA_ASSERT(PVDA_EQ(int, check_alloc(NULL, &reached), -1));
	PVDA_ASSERT(PVDA_EQ(int, reached, 0));
	PVDA_ASSERT(PVDA_EQ(int, check_alloc(&x, &reached), 0));
	PVDA_ASSERT(PVDA_EQ(int, reached, 1));
	PVDA_ASSERT(PVDA_EQ(int, check_alloc_label(NULL), -1));
	PVDA_ASSERT(PVDA_EQ(int, check_alloc_label(&x), 0));
}

PVDA_TEST(error_macros, check_call)
{
	int reached;
	PVDA_ASSERT(PVDA_EQ(int, check_call(-1, &reached), -1));
	PVDA_ASSERT(PVDA_EQ(int, reached, 0));
	PVDA_ASSERT(PVDA_EQ(int, check_call(-42, &reached), -1));  // any negative value is an error
	PVDA_ASSERT(PVDA_EQ(int, check_call(0, &reached), 0));
	PVDA_ASSERT(PVDA_EQ(int, reached, 1));
	PVDA_ASSERT(PVDA_EQ(int, check_call(5, &reached), 0));  // positive values are successes
	PVDA_ASSERT(PVDA_EQ(int, check_call_label(-1), -1));
	PVDA_ASSERT(PVDA_EQ(int, check_call_label(0), 0));
}

PVDA_TEST(error_macros, raise_error)
{
	PVDA_ASSERT(PVDA_EQ(int, raise_error(1), -1));
	PVDA_ASSERT(PVDA_EQ(int, raise_error(0), 0));
	PVDA_ASSERT(PVDA_EQ(int, raise_error_label(1), -1));
	PVDA_ASSERT(PVDA_EQ(int, raise_error_label(0), 0));
}

PVDA_TEST(error_macros, single_statement)
{
	PVDA_ASSERT(PVDA_EQ(int, macro_before_else(20), 0));
	PVDA_ASSERT(PVDA_EQ(int, macro_before_else(5), -1));
	PVDA_ASSERT(PVDA_EQ(int, macro_before_else(-1), 2));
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
