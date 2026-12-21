#ifndef PVDA_COMMON_COMPAT_H
#define PVDA_COMMON_COMPAT_H

/**
 * @file compat.h
 *
 * @brief The only place for platform- and compiler-specific code.
 *
 * Everything else in the project is strict ISO C17 and must not test `_WIN32`, `__APPLE__`, `__linux__` or
 * compiler macros, nor use compiler builtins or OS interfaces directly: it goes through the functions below.
 */

#include <stddef.h>
#include <stdint.h>
#include <time.h>

#ifdef __cplusplus
extern "C" {
#endif

/**
 * @brief Allocates @p size bytes aligned on @p alignment.
 *
 * @p size is rounded up to a multiple of @p alignment, as C17 `aligned_alloc` requires.
 *
 * @param alignment A power of two, at least `sizeof(void*)`.
 * @param size      The number of bytes needed.
 *
 * @return The allocated block, to release with pvda_aligned_free(), or NULL on failure.
 */
void* pvda_aligned_alloc(size_t alignment, size_t size);

/** @brief Releases a block from pvda_aligned_alloc(). NULL is accepted. */
void pvda_aligned_free(void* ptr);

/**
 * @brief Overwrites @p n bytes at @p ptr with zeros, in a way the compiler cannot optimize away.
 *
 * Use it on secret material (keys, RNG state) before releasing it.
 */
void pvda_secure_zero(void* ptr, size_t n);

/**
 * @brief Fills @p buf with @p n bytes from the operating system's cryptographic random source.
 *
 * @return 0 on success, -1 on failure.
 */
int pvda_os_random_bytes(void* buf, size_t n);

/**
 * @brief Converts @p t to local calendar time, safely with respect to threads.
 *
 * @return 0 on success, -1 on failure.
 */
int pvda_localtime(time_t t, struct tm* out);

/** @brief Marks a printf-like function: argument @p fmt_index is the format, @p first_arg the first value. */
#if defined(__GNUC__) || defined(__clang__)
#define PVDA_PRINTF_LIKE(fmt_index, first_arg) __attribute__((format(printf, fmt_index, first_arg)))
#else
#define PVDA_PRINTF_LIKE(fmt_index, first_arg)
#endif

/** @brief Number of leading zero bits of @p x, which must be non-zero. */
static inline int pvda_clz64(uint64_t x)
{
#if defined(__GNUC__) || defined(__clang__)
	return __builtin_clzll(x);
#else
	int n = 0;
	while (!(x & ((uint64_t)1 << 63)))
	{
		x <<= 1;
		++n;
	}
	return n;
#endif
}

/** @brief Number of bits set in @p x. */
static inline int pvda_popcount64(uint64_t x)
{
#if defined(__GNUC__) || defined(__clang__)
	return __builtin_popcountll(x);
#else
	x = x - ((x >> 1) & UINT64_C(0x5555555555555555));
	x = (x & UINT64_C(0x3333333333333333)) + ((x >> 2) & UINT64_C(0x3333333333333333));
	x = (x + (x >> 4)) & UINT64_C(0x0F0F0F0F0F0F0F0F);
	return (int)((x * UINT64_C(0x0101010101010101)) >> 56);
#endif
}

#ifdef __cplusplus
}
#endif

#endif
