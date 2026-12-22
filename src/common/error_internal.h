#ifndef PVDA_COMMON_ERROR_INTERNAL_H
#define PVDA_COMMON_ERROR_INTERNAL_H

/**
 * @file error_internal.h
 *
 * @brief Error propagation inside the library.
 *
 * A function that can fail declares `PvdaStatus status = PVDA_STATUS_OK;`, releases its resources after a
 * `cleanup:` label and returns `status`. The PVDA_TRY macros set `status` and jump to `cleanup` on failure.
 */

#include "common/log_internal.h"
#include "pvda/common/status.h"

/** @brief Evaluates @p expr, a PvdaStatus, and jumps to cleanup with it if it is an error. */
#define PVDA_TRY(expr)                \
	do                                \
	{                                 \
		status = (expr);              \
		if (status < 0) goto cleanup; \
	} while (0)

/** @brief Jumps to cleanup with PVDA_STATUS_ALLOC if @p ptr is NULL. */
#define PVDA_TRY_ALLOC(ptr)                                                                       \
	do                                                                                            \
	{                                                                                             \
		if (!(ptr))                                                                               \
		{                                                                                         \
			status = pvdai_log_print_error(PVDA_STATUS_ALLOC, "%s: allocation failed", __func__); \
			goto cleanup;                                                                         \
		}                                                                                         \
	} while (0)

/** @brief Logs a printf-formatted message and jumps to cleanup with the error status @p code. */
#define PVDA_FAIL(code, ...)                                 \
	do                                                       \
	{                                                        \
		status = pvdai_log_print_error((code), __VA_ARGS__); \
		goto cleanup;                                        \
	} while (0)

#endif
