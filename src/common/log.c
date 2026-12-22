#include <stdarg.h>
#include <stdio.h>

#include "common/log_internal.h"

static PvdaLogCallback* log_callback;
static void* log_user_data;

void pvda_log_set_callback(PvdaLogCallback* callback, void* user_data)
{
	log_callback  = callback;
	log_user_data = user_data;
}

static const char* level_name(PvdaLogLevel level)
{
	switch (level)
	{
		case PVDA_LOG_DEBUG:
			return "DEBUG";
		case PVDA_LOG_INFO:
			return "INFO";
		case PVDA_LOG_WARN:
			return "WARN";
		case PVDA_LOG_ERROR:
			return "ERROR";
	}
	return "?";
}

void pvda_log_print_stderr(PvdaLogLevel level, const char* message, void* user_data)
{
	(void)user_data;
	fprintf(stderr, "[pvda %s] %s\n", level_name(level), message);
}

PVDA_PRINTF_LIKE(2, 0) static void deliver(PvdaLogLevel level, const char* fmt, va_list args)
{
	if (!log_callback) return;
	char message[512];
	if (vsnprintf(message, sizeof(message), fmt, args) < 0) message[0] = '\0';
	log_callback(level, message, log_user_data);
}

void pvdai_log_print(PvdaLogLevel level, const char* fmt, ...)
{
	va_list args;
	va_start(args, fmt);
	deliver(level, fmt, args);
	va_end(args);
}

PvdaStatus pvdai_log_print_error(PvdaStatus status, const char* fmt, ...)
{
	va_list args;
	va_start(args, fmt);
	deliver(PVDA_LOG_ERROR, fmt, args);
	va_end(args);
	return status;
}
