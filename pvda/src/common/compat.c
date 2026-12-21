// Feature-test macros must come before any include: they expose the OS interfaces this file needs while the
// rest of the project stays strict ISO C17.
#if defined(__APPLE__)
#define _DARWIN_C_SOURCE
#elif !defined(_WIN32) && !defined(__FreeBSD__)  // FreeBSD exposes everything (arc4random_buf) by default
#define _POSIX_C_SOURCE 200809L
#define _DEFAULT_SOURCE
#endif

#include "compat.h"

#include <stdio.h>
#include <stdlib.h>

#if defined(_WIN32)
// windows.h must come before bcrypt.h, which include sorting would swap
// clang-format off
#include <windows.h>
#include <bcrypt.h>
#include <malloc.h>
// clang-format on
#pragma comment(lib, "bcrypt.lib")
#elif defined(__linux__)
#include <errno.h>
#include <sys/random.h>
#endif

void* pvda_aligned_alloc(size_t alignment, size_t size)
{
	if (alignment == 0 || (alignment & (alignment - 1)) != 0) return NULL;
	size_t rounded = (size + alignment - 1) / alignment * alignment;
	if (rounded < size) return NULL;  // overflow
	if (rounded == 0) rounded = alignment;
#if defined(_WIN32)
	return _aligned_malloc(rounded, alignment);
#else
	return aligned_alloc(alignment, rounded);
#endif
}

void pvda_aligned_free(void* ptr)
{
#if defined(_WIN32)
	_aligned_free(ptr);
#else
	free(ptr);
#endif
}

void pvda_secure_zero(void* ptr, size_t n)
{
	volatile unsigned char* p = ptr;
	while (n--) *p++ = 0;
}

int pvda_os_random_bytes(void* buf, size_t n)
{
#if defined(_WIN32)
	NTSTATUS status = BCryptGenRandom(NULL, (PUCHAR)buf, (ULONG)n, BCRYPT_USE_SYSTEM_PREFERRED_RNG);
	return status == 0 ? 0 : -1;

#elif defined(__APPLE__) || defined(__FreeBSD__)
	// arc4random_buf cannot fail: it aborts the program if the system source is broken.
	arc4random_buf(buf, n);
	return 0;

#elif defined(__linux__)
	// getrandom can return fewer bytes than requested (large requests, signals): loop until done.
	unsigned char* p = buf;
	while (n > 0)
	{
		ssize_t r = getrandom(p, n, 0);
		if (r < 0)
		{
			if (errno == EINTR) continue;
			return -1;
		}
		p += r;
		n -= (size_t)r;
	}
	return 0;

#else
	// Fallback for other systems: slow, but portable across POSIX systems.
	FILE* f = fopen("/dev/urandom", "rb");
	if (!f) return -1;
	size_t r = fread(buf, 1, n, f);
	fclose(f);
	return r == n ? 0 : -1;
#endif
}

int pvda_localtime(time_t t, struct tm* out)
{
#if defined(_WIN32)
	return localtime_s(out, &t) == 0 ? 0 : -1;
#else
	return localtime_r(&t, out) != NULL ? 0 : -1;
#endif
}
