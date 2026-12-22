#include <stdio.h>
#include <string.h>

#include "common/log_internal.h"
#include "pvda/common/log.h"
#include "pvda/common/status.h"
#include "pvda_test.h"

// Tests of the log callback and of the status messages.

typedef struct
{
	int calls;
	PvdaLogLevel level;
	char message[600];
} LogRecord;

static void record(PvdaLogLevel level, const char* message, void* user_data)
{
	LogRecord* r = user_data;
	r->calls++;
	r->level = level;
	strncpy(r->message, message, sizeof(r->message) - 1);
}

PVDA_TEST(log, silent_without_callback)
{
	pvda_log_set_callback(NULL, NULL);
	pvdai_log_print(PVDA_LOG_ERROR, "not delivered");
	PVDA_ASSERT(PVDA_EQ(int, pvdai_log_print_error(PVDA_STATUS_RNG, "not delivered"), PVDA_STATUS_RNG));
}

PVDA_TEST(log, callback_receives_level_and_formatted_message)
{
	LogRecord info = {0}, error = {0}, removed = {0};
	pvda_log_set_callback(record, &info);
	pvdai_log_print(PVDA_LOG_INFO, "value=%d text=%s", 42, "ok");
	pvda_log_set_callback(record, &error);
	PvdaStatus returned = pvdai_log_print_error(PVDA_STATUS_SIZE_MISMATCH, "size %u", 3u);
	pvda_log_set_callback(NULL, &removed);
	pvdai_log_print(PVDA_LOG_WARN, "after removal");

	PVDA_ASSERT(PVDA_EQ(int, info.calls, 1));
	PVDA_ASSERT(PVDA_EQ(int, info.level, PVDA_LOG_INFO));
	PVDA_ASSERT(strcmp(info.message, "value=42 text=ok") == 0);
	PVDA_ASSERT(PVDA_EQ(int, returned, PVDA_STATUS_SIZE_MISMATCH));
	PVDA_ASSERT(PVDA_EQ(int, error.calls, 1));
	PVDA_ASSERT(PVDA_EQ(int, error.level, PVDA_LOG_ERROR));
	PVDA_ASSERT(strcmp(error.message, "size 3") == 0);
	PVDA_ASSERT(PVDA_EQ(int, removed.calls, 0));
}

PVDA_TEST(log, long_message_is_truncated)
{
	LogRecord r = {0};
	char long_text[1000];
	memset(long_text, 'x', sizeof(long_text) - 1);
	long_text[sizeof(long_text) - 1] = '\0';
	pvda_log_set_callback(record, &r);
	pvdai_log_print(PVDA_LOG_DEBUG, "%s", long_text);
	pvda_log_set_callback(NULL, NULL);
	PVDA_ASSERT(PVDA_EQ(int, r.calls, 1));
	PVDA_ASSERT(strlen(r.message) > 0 && strlen(r.message) < sizeof(long_text) - 1);
}

PVDA_TEST(log, status_messages)
{
	static const PvdaStatus all[] = {
	    PVDA_STATUS_OK,      PVDA_STATUS_ALLOC, PVDA_STATUS_INVALID_ARGUMENT, PVDA_STATUS_SIZE_MISMATCH,
	    PVDA_STATUS_BACKEND, PVDA_STATUS_RNG};
	for (size_t i = 0; i < sizeof(all) / sizeof(all[0]); ++i)
	{
		PVDA_ASSERT(all[i] <= 0);
		PVDA_ASSERT(strcmp(pvda_status_get_message(all[i]), "unknown status") != 0);
		for (size_t j = 0; j < i; ++j)
			PVDA_ASSERT(strcmp(pvda_status_get_message(all[i]), pvda_status_get_message(all[j])) != 0);
	}
	PVDA_ASSERT(strcmp(pvda_status_get_message((PvdaStatus)-100), "unknown status") == 0);
}

PVDA_TEST(log, print_stderr_names_every_level)
{
	pvda_test_capture(stderr);
	pvda_log_print_stderr(PVDA_LOG_DEBUG, "a", NULL);
	pvda_log_print_stderr(PVDA_LOG_INFO, "b", NULL);
	pvda_log_print_stderr(PVDA_LOG_WARN, "c", NULL);
	pvda_log_print_stderr(PVDA_LOG_ERROR, "d %d", NULL);
	const char* text = pvda_test_captured();
	PVDA_ASSERT_MSG(strcmp(text, "[pvda DEBUG] a\n[pvda INFO] b\n[pvda WARN] c\n[pvda ERROR] d %d\n") == 0,
	                "stderr: %s", text);
}
