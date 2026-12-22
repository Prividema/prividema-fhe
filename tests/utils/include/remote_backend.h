#ifndef PVDA_TESTS_REMOTE_BACKEND_H
#define PVDA_TESTS_REMOTE_BACKEND_H

#include <stdint.h>

#include "pvda/adapter/backend.h"

/**
 * @file remote_backend.h
 *
 * @brief A backend whose memory the host cannot access.
 *
 * It computes with spqlios-arithmetic. The addresses it returns, of coefficients as well as of DFT and prepared
 * objects, are outside of the memory of the process: reading or writing through them crashes. They support the pointer
 * arithmetic of the views. Only the functions of the backend translate them.
 */

/** @brief Same as pvda_backend_new_spqlios, with memory that the host cannot access. */
PvdaBackend* pvda_test_backend_new_remote(uint64_t nn);

#endif
