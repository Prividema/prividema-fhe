#include <errno.h>
#include <stdio.h>
#include <string.h>

#include "logger.h"
#include "pvda_test.h"

PVDA_TEST(test_one_log, test_log)
{
	printf("==== test_one_log ====\n");
	printf("Expecting 1 error message.\n");
	set_log_flag(LOG_ERROR);
	int a = log_message(LOG_DEBUG, "This is a  Debug message.");  // Should be no print
	int b = log_message(LOG_INFO, "This is an Info  message.");   // Should be no print
	int c = log_message(LOG_WARN, "This is a  Warn  message.");   // Should be no print
	int d = log_message(LOG_ERROR, "This is an Error message.");

	PVDA_ASSERT(a == 0);
	PVDA_ASSERT(b == 0);
	PVDA_ASSERT(c == 0);
	PVDA_ASSERT(d < 0);
}

PVDA_TEST(test_all_logs, test_log)
{
	printf("==== test_all_logs ====\n");
	printf("Expecting 4 messages of different types.\n");
	set_log_flag(LOG_ERROR | LOG_WARN | LOG_INFO | LOG_DEBUG);
	int a = log_message(LOG_DEBUG, "This is a  Debug message.");
	int b = log_message(LOG_INFO, "This is an Info  message.");
	int c = log_message(LOG_WARN, "This is a  Warn  message.");
	int d = log_message(LOG_ERROR, "This is an Error message.");

	PVDA_ASSERT(a == 0);
	PVDA_ASSERT(b == 0);
	PVDA_ASSERT(c == 0);
	PVDA_ASSERT(d < 0);
	printf("\n");
}

PVDA_TEST(test_log_perror, test_log)
{
	printf("==== test_log_perror ====\n");
	printf("Expecting an error message.\n");

	errno = ENOMEM;
	int a = log_perror("Test ENOMEM");
	PVDA_ASSERT(a < 0);
	printf("\n");
}

PVDA_TEST(test_log_is_null, test_log)
{
	printf("==== test_log_is_null ====\n");
	printf("Expecting a single error message.\n");
	int* p = NULL;
	errno  = ENOMEM;  // Simulates a malloc failure
	int np = 3;
	int a  = log_is_null(p, "Test null pointer");
	int b  = log_is_null(&np, "Test non-null pointer");  // Should be no print

	PVDA_ASSERT(a < 0);
	PVDA_ASSERT(b == 0);
	printf("\n");
}
PVDA_TEST(test_log_filtered, test_log)
{
	// A filtered message prints nothing, but an error is still reported as a failure
	set_log_flag(0);
	PVDA_ASSERT(log_message(LOG_ERROR, "filtered error") < 0);
	PVDA_ASSERT(log_message(LOG_WARN, "filtered warning") == 0);
	PVDA_ASSERT(log_message(LOG_DEBUG, "filtered debug %d", 3) == 0);
	errno = EINVAL;
	PVDA_ASSERT(log_perror("filtered perror") < 0);
	PVDA_ASSERT(log_is_null(NULL, "filtered null") < 0);
}

PVDA_TEST(test_log_user_levels, test_log)
{
	pvda_test_capture_stdout();
	set_log_flag(LOG_USR1 | LOG_USR4);
	PVDA_ASSERT(log_message(LOG_USR1, "user %s", "one") == 0);
	PVDA_ASSERT(log_message(LOG_USR2, "not printed") == 0);
	PVDA_ASSERT(log_message(LOG_USR4, "user four") == 0);
	fflush(stdout);

	char out[256] = {0};
	snprintf(out, sizeof(out), "%s", pvda_test_captured_stdout());
	PVDA_ASSERT_MSG(strstr(out, "USR1: user one") != NULL, "output: %s", out);
	PVDA_ASSERT_MSG(strstr(out, "USR4: user four") != NULL, "output: %s", out);
	PVDA_ASSERT_MSG(strstr(out, "not printed") == NULL, "output: %s", out);
}

PVDA_TEST(test_log_format, test_log)
{
	pvda_test_capture_stdout();
	set_log_flag(LOG_INFO);
	PVDA_ASSERT(log_message(LOG_INFO, "value=%d text=%s", 42, "ok") == 0);
	fflush(stdout);

	char out[256] = {0};
	snprintf(out, sizeof(out), "%s", pvda_test_captured_stdout());
	// "[YYYY-MM-DD HH:MM:SS] INFO : value=42 text=ok\n"
	PVDA_ASSERT_MSG(out[0] == '[' && out[20] == ']', "output: %s", out);
	PVDA_ASSERT_MSG(strstr(out, "] INFO : value=42 text=ok\n") != NULL, "output: %s", out);
}
