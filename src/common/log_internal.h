#ifndef PVDA_COMMON_LOG_INTERNAL_H
#define PVDA_COMMON_LOG_INTERNAL_H

#include "common/compat_internal.h"
#include "pvda/common/log.h"
#include "pvda/common/status.h"

#ifdef __cplusplus
extern "C" {
#endif

/** @brief Sends a printf-formatted message to the installed callback, if any. */
void pvdai_log_print(PvdaLogLevel level, const char* fmt, ...) PVDA_PRINTF_LIKE(2, 3);

/** @brief Sends a printf-formatted error message to the installed callback, if any, and returns @p status. */
PvdaStatus pvdai_log_print_error(PvdaStatus status, const char* fmt, ...) PVDA_PRINTF_LIKE(2, 3);

#ifdef __cplusplus
}
#endif

#endif
