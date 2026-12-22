#ifndef PVDA_GLWE_GLWE_INTERNAL_H
#define PVDA_GLWE_GLWE_INTERNAL_H

#include "pvda/adapter/backend.h"
#include "pvda/glwe/params.h"
#include "pvda/glwe/sk.h"

#ifdef __cplusplus
extern "C" {
#endif

/**
 * @brief 0 if a and b have the same ring dimension, number of mask polynomials and base, else a negative PvdaStatus.
 */
int pvdai_glwe_params_check_shape(const PvdaGlweParams* a, const PvdaGlweParams* b);

/**
 * @brief 0 if an object of backend other may be used with be, else PVDA_STATUS_SIZE_MISMATCH if their ring dimensions
 * differ, and PVDA_STATUS_INVALID_ARGUMENT otherwise.
 */
int pvdai_glwe_check_backend(const PvdaBackend* be, const PvdaBackend* other);

/** @brief 0 if params is a layout pvda_glwe_params_init can produce, else PVDA_STATUS_INVALID_ARGUMENT. */
int pvdai_glwe_params_check(const PvdaGlweParams* params);

/** @brief 0 if sk belongs to be and has the ring dimension and number of mask polynomials of params. */
int pvdai_glwe_check_key(const PvdaBackend* be, const PvdaGlweParams* params, const PvdaGlweSkPrep* sk);

#ifdef __cplusplus
}
#endif

#endif
