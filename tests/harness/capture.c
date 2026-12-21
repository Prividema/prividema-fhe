// Capturing stdout needs file-descriptor duplication, which ISO C does not have: this is the only
// platform-specific file of the harness. Feature-test macros must come before any include.
#if !defined(_WIN32)
#define _POSIX_C_SOURCE 200809L
#endif

#include <stdio.h>
#include <string.h>

#include "pvda_test.h"

#if defined(_WIN32)
#include <io.h>
#define pvdat_dup    _dup
#define pvdat_dup2   _dup2
#define pvdat_close  _close
#define pvdat_fileno _fileno
#else
#include <unistd.h>
#define pvdat_dup    dup
#define pvdat_dup2   dup2
#define pvdat_close  close
#define pvdat_fileno fileno
#endif

void pvdat_capture_abort(void);

static FILE* capture_file = NULL;  // where stdout goes during a capture
static int saved_stdout   = -1;    // the original stdout
static char captured[1 << 16];

/** @brief Puts the original stdout back. Returns 0 if a capture was in progress. */
static int capture_stop(void)
{
	if (!capture_file) return -1;
	fflush(stdout);
	pvdat_dup2(saved_stdout, pvdat_fileno(stdout));
	pvdat_close(saved_stdout);
	saved_stdout = -1;
	return 0;
}

void pvda_test_capture_stdout(void)
{
	pvdat_capture_abort();
	fflush(stdout);
	captured[0]  = '\0';
	capture_file = tmpfile();
	saved_stdout = pvdat_dup(pvdat_fileno(stdout));
	if (!capture_file || saved_stdout < 0 || pvdat_dup2(pvdat_fileno(capture_file), pvdat_fileno(stdout)) < 0)
	{
		if (saved_stdout >= 0) pvdat_close(saved_stdout);
		if (capture_file) fclose(capture_file);
		capture_file = NULL;
		saved_stdout = -1;
		PVDA_SKIP("cannot capture stdout on this system");
	}
}

const char* pvda_test_captured_stdout(void)
{
	if (capture_stop() != 0) return captured;
	rewind(capture_file);
	size_t len    = fread(captured, 1, sizeof(captured) - 1, capture_file);
	captured[len] = '\0';
	fclose(capture_file);
	capture_file = NULL;
	return captured;
}

void pvdat_capture_abort(void)
{
	if (capture_stop() != 0) return;
	fclose(capture_file);
	capture_file = NULL;
}
