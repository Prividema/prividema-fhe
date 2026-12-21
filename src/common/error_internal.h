#ifndef PVDA_COMMON_ERROR_INTERNAL_H
#define PVDA_COMMON_ERROR_INTERNAL_H

/**
 * @file error_internal.h
 *
 * @brief Error propagation inside the library.
 *
 * A function that can fail declares `PvdaStatus status = PVDA_STATUS_OK;`, releases its resources after a
 * `cleanup:` label and returns `status`. The PVDA_TRY macros set `status` and jump to `cleanup` on failure.
 *
 * The CHECK_ and RAISE_ macros log and jump to a label, and the function returns its own error value.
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

/** @brief Logs @p m and jumps to cleanup if @p ptr is NULL. */
#define CHECK_ALLOC(ptr, m) CHECK_ALLOC_LABEL(ptr, m, cleanup)

/** @brief Logs @p m and jumps to @p label if @p ptr is NULL. */
#define CHECK_ALLOC_LABEL(ptr, m, label)                         \
	do                                                           \
	{                                                            \
		if (!(ptr))                                              \
		{                                                        \
			pvdai_log_print_error(PVDA_STATUS_ALLOC, "%s", (m)); \
			goto label;                                          \
		}                                                        \
	} while (0)

/** @brief Logs @p m and jumps to cleanup. */
#define RAISE_ERROR(m) RAISE_ERROR_LABEL(m, cleanup)

/** @brief Logs @p m and jumps to @p label. */
#define RAISE_ERROR_LABEL(m, label)                 \
	do                                              \
	{                                               \
		pvdai_log_print(PVDA_LOG_ERROR, "%s", (m)); \
		goto label;                                 \
	} while (0)

/** @brief Logs @p m and jumps to cleanup if @p expr is negative. */
#define CHECK_CALL(expr, m) CHECK_CALL_LABEL(expr, m, cleanup)

/** @brief Logs @p m and jumps to @p label if @p expr is negative. */
#define CHECK_CALL_LABEL(expr, m, label)                \
	do                                                  \
	{                                                   \
		if ((expr) < 0)                                 \
		{                                               \
			pvdai_log_print(PVDA_LOG_ERROR, "%s", (m)); \
			goto label;                                 \
		}                                               \
	} while (0)

#endif
