#ifndef PVDA_BACKEND_H
#define PVDA_BACKEND_H

#include <stdint.h>

#include "pvda_types.h"
#include "rng.h"

#ifdef __cplusplus
extern "C" {
#endif

/**
 * @file backend.h
 *
 * @brief The backend: the implementation of the transform-domain arithmetic for one ring dimension.
 *
 * A backend is created by the constructor of its implementation and freed with pvda_delete_backend. Objects created
 * with a backend are used with that backend only.
 */

/** @brief Opaque backend. */
typedef struct pvda_module_t PvdaBackend;

/**
 * @brief Creates a backend on spqlios-arithmetic (FFT64).
 *
 * @param nn The ring dimension, a power of two, at least 2
 *
 * @return The backend, or NULL if nn is invalid or the allocation fails.
 */
PvdaBackend* pvda_new_spqlios_backend(int nn);

/** @brief Frees a backend. Accepts NULL. */
void pvda_delete_backend(PvdaBackend* module);

/** @brief Returns the ring dimension of a backend. */
uint64_t pvda_module_extract_nn(const PvdaBackend* module);

// =============================================
// |                                           |
// |              RNG of the backend           |
// |                                           |
// =============================================

/**
 * @brief Replaces the RNG of a backend, which key generation, encryption and sampling draw from.
 *
 * A new backend holds an RNG of type pvda_rng_get_default_type() in system mode. Calling this function again with the
 * same seed restarts the stream from the beginning.
 *
 * @retval -1 if type is not available or the RNG creation fails. The previous RNG of the backend is then kept.
 */
int pvda_backend_set_rng(PvdaBackend* module, PvdaRngType type, const PvdaSeed* seed);

#ifdef __cplusplus
}
#endif

#endif
