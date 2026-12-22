#ifndef PVDA_COMMON_LOG_H
#define PVDA_COMMON_LOG_H

#include "pvda/common/api.h"

/**
 * @file log.h
 *
 * @brief Messages from the library.
 *
 * The library prints nothing by default. A program that wants its messages installs a callback.
 */

#ifdef __cplusplus
extern "C" {
#endif

/** @brief Severity of a message. */
typedef enum pvda_log_level {
	PVDA_LOG_DEBUG,  ///< Diagnostic detail
	PVDA_LOG_INFO,   ///< Normal operation
	PVDA_LOG_WARN,   ///< Unexpected, but the operation continues
	PVDA_LOG_ERROR,  ///< The operation fails
} PvdaLogLevel;

/** @brief Receives each message of the library, without a trailing newline. */
typedef void PvdaLogCallback(PvdaLogLevel level, const char* message, void* user_data);

/**
 * @brief Installs the callback that receives the messages, or removes it with NULL.
 *
 * The callback is shared by the whole program. Install it before other threads use the library.
 */
PVDA_API void pvda_log_set_callback(PvdaLogCallback* callback, void* user_data);

/** @brief A callback that writes each message to stderr, prefixed with its level. */
PVDA_API void pvda_log_print_stderr(PvdaLogLevel level, const char* message, void* user_data);

#ifdef __cplusplus
}
#endif

#endif
