#ifndef PVDA_COMMON_SCRATCH_INTERNAL_H
#define PVDA_COMMON_SCRATCH_INTERNAL_H

#include <stddef.h>

#ifdef __cplusplus
extern "C" {
#endif

/**
 * @file scratch_internal.h
 *
 * @brief Reusable temporary memory.
 *
 * A function that takes a PvdaScratch* gets its temporary buffers from it, makes no heap allocation, and fails if the
 * scratch is too small. Its `_scratch_bytes` query returns the size it takes. With NULL, it allocates the buffers.
 *
 * Buffers are taken in a stack: release them in the reverse order of the takes. Each buffer is aligned to 64 bytes
 * and uses pvdai_scratch_bytes(bytes) bytes of the scratch, so a `_scratch_bytes` query returns the sum of
 * pvdai_scratch_bytes over the buffers its function takes at the same time. A scratch is not thread-safe.
 */

/** @brief Opaque scratch memory. */
typedef struct pvda_scratch PvdaScratch;

/** @brief Allocates a scratch of at least `bytes` bytes. @return NULL on failure. */
PvdaScratch* pvdai_scratch_new(size_t bytes);

/** @brief Frees a scratch. Accepts NULL. */
void pvdai_scratch_free(PvdaScratch* scratch);

/** @brief Bytes of scratch used by a buffer of `bytes` bytes: `bytes` rounded up to the alignment. */
size_t pvdai_scratch_bytes(size_t bytes);

/**
 * @brief Takes a buffer of `bytes` bytes from scratch, or allocates it when scratch is NULL.
 *
 * @param mark Receives the value to pass to pvdai_scratch_release.
 *
 * @return The buffer, or NULL if the scratch is too small or the allocation fails.
 */
void* pvdai_scratch_take(PvdaScratch* scratch, size_t bytes, size_t* mark);

/**
 * @brief Gives back a buffer returned by pvdai_scratch_take (frees it when scratch is NULL). Accepts a NULL buffer.
 *
 * Buffers taken from the same scratch after this one are given back with it.
 */
void pvdai_scratch_release(PvdaScratch* scratch, void* buf, size_t mark);

#ifdef __cplusplus
}
#endif

#endif
