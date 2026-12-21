#ifndef PVDA_GLWE_GLWE_INTERNAL_H
#define PVDA_GLWE_GLWE_INTERNAL_H

#include "pvda/adapter/backend.h"
#include "pvda/glwe/params.h"

#ifdef __cplusplus
extern "C" {
#endif

/**
 * @brief 0 if a and b have the same ring dimension, number of mask polynomials and base, else a negative PvdaStatus.
 */
int pvdai_glwe_params_check_shape(const PvdaGlweParams* a, const PvdaGlweParams* b);

/** @brief 0 if an object of backend other may be used with be, else PVDA_STATUS_SIZE_MISMATCH. */
int pvdai_glwe_check_backend(const PvdaBackend* be, const PvdaBackend* other);

#ifdef __cplusplus
}
#endif

#endif
