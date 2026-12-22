#ifndef PVDA_ADAPTER_IMPLS_RNG_OPENSSL_H
#define PVDA_ADAPTER_IMPLS_RNG_OPENSSL_H

#include "adapter/rng_private.h"

/**
 * @file rng_openssl.h
 *
 * OpenSSL RNG implementation: RAND_bytes, or AES-256-CTR when seeded.
 */

/**
 * @brief Sets up rng as the OpenSSL RNG implementation.
 *
 * @param rng   The RNG, whose virtual table already holds the generic distributions. Its state is left NULL in
 *              system mode.
 * @param seed  NULL for system mode, the seed for seeded (AES-256-CTR) mode.
 *
 * The seed is converted into an AES-256 key (the 32 seed bytes). The 128-bit counter block (IV) starts at 0, and
 * the random stream is the AES-256-CTR keystream, i.e. AES_key(0), AES_key(1), ...
 */
int pvdai_rng_openssl_init(PvdaRng* rng, const PvdaSeed* seed);

#endif
