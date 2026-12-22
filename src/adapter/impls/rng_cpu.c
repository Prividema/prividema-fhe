#include "adapter/impls/rng_cpu.h"

#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#include "common/compat_internal.h"
#include "common/log_internal.h"

// =============================================
// |                                           |
// |              System mode                  |
// |                                           |
// =============================================

// The system source lives in compat.c, with every other OS-specific piece of code.
static int cpu_system_bytes(PvdaRng* rng, void* buf, size_t n)
{
	(void)rng;
	if (pvdai_os_sample_bytes(buf, n) != 0)
		return pvdai_log_print_error(PVDA_STATUS_RNG, "the operating system's random source failed");
	return 0;
}

// =============================================
// |                                           |
// |              Seeded mode: ChaCha20        |
// |                                           |
// =============================================

static inline uint32_t rotl32(uint32_t x, int r) { return (x << r) | (x >> (32 - r)); }

#define CHACHA_QR(a, b, c, d)  \
	do                         \
	{                          \
		a += b;                \
		d = rotl32(d ^ a, 16); \
		c += d;                \
		b = rotl32(b ^ c, 12); \
		a += b;                \
		d = rotl32(d ^ a, 8);  \
		c += d;                \
		b = rotl32(b ^ c, 7);  \
	} while (0)

void pvdai_chacha20_block(const uint32_t key[8], uint64_t counter, uint64_t nonce, uint8_t out[64])
{
	// "expand 32-byte k"
	uint32_t in[16] = {0x61707865,
	                   0x3320646e,
	                   0x79622d32,
	                   0x6b206574,
	                   key[0],
	                   key[1],
	                   key[2],
	                   key[3],
	                   key[4],
	                   key[5],
	                   key[6],
	                   key[7],
	                   (uint32_t)counter,
	                   (uint32_t)(counter >> 32),
	                   (uint32_t)nonce,
	                   (uint32_t)(nonce >> 32)};
	uint32_t x[16];
	memcpy(x, in, sizeof(x));

	for (int i = 0; i < 10; ++i)
	{
		// Column rounds
		CHACHA_QR(x[0], x[4], x[8], x[12]);
		CHACHA_QR(x[1], x[5], x[9], x[13]);
		CHACHA_QR(x[2], x[6], x[10], x[14]);
		CHACHA_QR(x[3], x[7], x[11], x[15]);
		// Diagonal rounds
		CHACHA_QR(x[0], x[5], x[10], x[15]);
		CHACHA_QR(x[1], x[6], x[11], x[12]);
		CHACHA_QR(x[2], x[7], x[8], x[13]);
		CHACHA_QR(x[3], x[4], x[9], x[14]);
	}

	for (int i = 0; i < 16; ++i)
	{
		uint32_t v     = x[i] + in[i];
		out[4 * i + 0] = (uint8_t)v;
		out[4 * i + 1] = (uint8_t)(v >> 8);
		out[4 * i + 2] = (uint8_t)(v >> 16);
		out[4 * i + 3] = (uint8_t)(v >> 24);
	}
}

typedef struct
{
	uint32_t key[8];
	uint64_t counter;   ///< Next block to generate
	uint8_t block[64];  ///< Current keystream block
	size_t pos;         ///< Bytes of block already used
} ChaChaState;

static int cpu_chacha_bytes(PvdaRng* rng, void* buf, size_t n)
{
	ChaChaState* st = rng->state;
	uint8_t* out    = buf;
	while (n > 0)
	{
		if (st->pos == 64)
		{
			pvdai_chacha20_block(st->key, st->counter++, 0, st->block);
			st->pos = 0;
		}
		size_t take = 64 - st->pos < n ? 64 - st->pos : n;
		memcpy(out, st->block + st->pos, take);
		st->pos += take;
		out += take;
		n -= take;
	}
	return 0;
}

static void cpu_chacha_delete(void* state)
{
	if (!state) return;
	// Do not leave the key in freed memory
	pvdai_mem_zero_secure(state, sizeof(ChaChaState));
	free(state);
}

// =============================================
// |                                           |
// |              Init                         |
// |                                           |
// =============================================

int pvdai_rng_cpu_init(PvdaRng* rng, const PvdaSeed* seed)
{
	if (!seed)
	{
		rng->vt.bytes = cpu_system_bytes;
		return 0;
	}

	ChaChaState* st = calloc(1, sizeof(ChaChaState));
	if (!st) return pvdai_log_print_error(PVDA_STATUS_ALLOC, "%s", "ChaCha20 state allocation failed");

	// Seed conversion: the 32 seed bytes are the ChaCha20 key, as 8 little-endian words.
	for (int i = 0; i < 8; ++i)
	{
		const uint8_t* b = seed->bytes + 4 * i;
		st->key[i]       = (uint32_t)b[0] | (uint32_t)b[1] << 8 | (uint32_t)b[2] << 16 | (uint32_t)b[3] << 24;
	}
	st->counter = 0;
	st->pos     = 64;  // no block generated yet

	rng->state         = st;
	rng->vt.bytes      = cpu_chacha_bytes;
	rng->vt.free_state = cpu_chacha_delete;
	return 0;
}
