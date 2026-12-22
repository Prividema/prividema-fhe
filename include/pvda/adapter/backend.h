#ifndef PVDA_ADAPTER_BACKEND_H
#define PVDA_ADAPTER_BACKEND_H

#include <stdint.h>

#include "pvda/common/api.h"
#include "pvda/types/poly.h"

#ifdef __cplusplus
extern "C" {
#endif

/**
 * @file backend.h
 *
 * @brief The backend: the implementation of the transform-domain arithmetic for one ring dimension.
 *
 * A backend is created by the constructor of its implementation and freed with pvda_backend_free. Objects created
 * with a backend are used with that backend only, except as the input of pvda_biv_copy and pvda_glwe_copy, and are
 * freed before it.
 */

/** @brief Opaque backend. */
typedef struct pvda_backend PvdaBackend;

/**
 * @brief Creates a backend on spqlios-arithmetic (FFT64).
 *
 * @param nn The ring dimension, a power of two, at least 2
 *
 * @return The backend, or NULL if nn is invalid or the allocation fails. spqlios does not check the allocation of its
 * own tables, so the program can crash if there is no memory for them.
 */
PVDA_API PvdaBackend* pvda_backend_new_spqlios(uint64_t nn);

/** @brief Frees a backend. Accepts NULL. */
PVDA_API void pvda_backend_free(PvdaBackend* be);

/** @brief Returns the ring dimension of a backend. */
PVDA_API uint64_t pvda_backend_get_nn(const PvdaBackend* be);

#ifdef __cplusplus
}
#endif

#endif
