#ifndef PVDA_COMMON_SCRATCH_H
#define PVDA_COMMON_SCRATCH_H

#include <stddef.h>

#ifdef __cplusplus
extern "C" {
#endif

/**
 * @file scratch.h
 *
 * @brief Caller-owned temporary memory.
 *
 * A function that needs temporary buffers takes an optional PvdaScratch* as its last argument. With NULL, it
 * allocates the buffers itself. With a scratch, it takes them from the scratch, makes no heap allocation, and fails
 * if the scratch is too small. Its `_scratch_bytes` query returns the size it takes.
 *
 * A scratch is not thread-safe: use one per thread.
 */

/** @brief Opaque scratch memory. */
typedef struct pvda_scratch PvdaScratch;

/**
 * @brief Allocates a scratch of at least `bytes` bytes.
 *
 * @return The scratch, or NULL if the allocation fails.
 */
PvdaScratch* pvda_scratch_new(size_t bytes);

/** @brief Frees a scratch. Accepts NULL. */
void pvda_scratch_free(PvdaScratch* scratch);

#ifdef __cplusplus
}
#endif

#endif
