#ifndef PVDA_ADAPTER_IMPLS_RNG_CPU_H
#define PVDA_ADAPTER_IMPLS_RNG_CPU_H

#include <stddef.h>

#include "adapter/rng_private.h"

/**
 * @file rng_cpu.h
 *
 * CPU RNG implementation: system randomness of the OS, or ChaCha20 when seeded.
 */

/**
 * @brief Sets up rng as the CPU RNG implementation.
 *
 * @param rng   The RNG, whose virtual table already holds the generic distributions. Its state is left NULL in
 *              system mode.
 * @param seed  NULL for system mode, the seed for seeded (ChaCha20) mode.
 *
 * The seed is converted into a ChaCha20 key: the 32 seed bytes, read as eight little-endian 32-bit words.
 * The nonce is 0 and the 64-bit block counter starts at 0 (original ChaCha20 layout).
 */
int pvdai_rng_cpu_init(PvdaRng* rng, const PvdaSeed* seed);

/**
 * @brief Computes one 64-byte ChaCha20 block (20 rounds) for the given key, 64-bit counter and 64-bit nonce.
 *
 * Exposed for testing against reference vectors.
 */
void pvdai_chacha20_block(const uint32_t key[8], uint64_t counter, uint64_t nonce, uint8_t out[64]);

#endif
