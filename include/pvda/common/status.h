#ifndef PVDA_COMMON_STATUS_H
#define PVDA_COMMON_STATUS_H

#include "pvda/common/api.h"

/**
 * @file status.h
 *
 * @brief Status codes returned by the functions that can fail.
 */

#ifdef __cplusplus
extern "C" {
#endif

/** @brief Result of a function that can fail: PVDA_STATUS_OK, or a negative error code. */
typedef enum pvda_status {
	PVDA_STATUS_OK               = 0,   ///< Success
	PVDA_STATUS_ALLOC            = -1,  ///< A memory allocation failed
	PVDA_STATUS_INVALID_ARGUMENT = -2,  ///< An argument is outside its valid range
	PVDA_STATUS_SIZE_MISMATCH    = -3,  ///< Operands have incompatible sizes or ring dimensions
	PVDA_STATUS_BACKEND          = -4,  ///< The backend cannot perform the operation
	PVDA_STATUS_RNG              = -5,  ///< The random number generator failed
} PvdaStatus;

/** @brief Returns a short description of a status. Unknown values give "unknown status". */
PVDA_API const char* pvda_status_get_message(PvdaStatus status);

#ifdef __cplusplus
}
#endif

#endif
