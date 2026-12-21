#ifndef LOGGER_H
#define LOGGER_H

/**
 * @file logger.h
 *
 * @brief Prividema utility file for logging
 */

/**
 * @brief Represents the log level used in the program.
 *
 * This enumeration defines different flags that represent the log levels we can use while executing the program.
 * The user can choose the type of log by ORing the different flags in the enumeration.
 */
#include <stdint.h>

#include "compat.h"
typedef enum {
	/// Detailed diagnostic information for developers.
	LOG_DEBUG = 1u << 0,

	/// General operational events showing that the system is functioning normally.
	LOG_INFO = 1u << 1,

	/// Something unexpected happened or might become a problem, but the system can continue running.
	LOG_WARN = 1u << 2,

	/// A failure occurred that prevented part of the system from functioning correctly.
	LOG_ERROR = 1u << 3,

	/// User-defined flag 1
	LOG_USR1 = 1u << 4,

	/// User-defined flag 2
	LOG_USR2 = 1u << 5,

	/// User-defined flag 3
	LOG_USR3 = 1u << 6,

	/// User-defined flag 4
	LOG_USR4 = 1u << 7,
} LogLevel;

/**
 * @brief Contains the log levels the user wants to display.
 *
 * This global variable contains the log levels the user wants to display.
 * The value is set by ORing the chosen flags in `LogLevel`.
 * Its default value is 0xF which covers all the non user-defined messages.
 */
extern uint8_t LOG_FLAG;

/**
 * @brief Sets the program's log flag.
 *
 * Updates the global variable `LOG_FLAG`.
 * The value should be an OR between chosen flags in `LogLevel`.
 *
 * @param flag The new value of `LOG_FLAG`.
 */
void set_log_flag(unsigned char flag);

/**
 * @brief Logs a message with string formatting.
 *
 * @param level The log level.
 * @param fmt   The printf-style format string, followed by its arguments.
 *
 * @retval -1 if the level is `LOG_ERROR` and `LOG_ERROR` is enabled in `LOG_FLAG`.
 * @retval 0 otherwise (including when the level is masked out of `LOG_FLAG`).
 *
 * @note The formatting works like `printf`.
 */
int log_message(LogLevel level, const char* fmt, ...) PVDA_PRINTF_LIKE(2, 3);

/**
 * @brief Logs a syscall error like perror but with `LOG_ERROR` flag.
 *
 * @param header The perror message header.
 *
 * @return -1 (as a syscall error is often fatal), or 0 if `LOG_ERROR` is masked out of `LOG_FLAG`.
 */
int log_perror(const char* header);

/**
 * @brief Checks if a pointer is NULL. Log a syscall error like log_perror if so.
 *
 * @param ptr The pointer to test.
 *
 * @param header The perror message header.
 *
 * @retval -1 if the pointer is NULL (and `LOG_ERROR` is enabled in `LOG_FLAG`).
 * @retval 0 otherwise.
 */
int log_is_null(void* ptr, const char* header);

#endif  // LOGGER_H
