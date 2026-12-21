#include "adapter/impls/rng_openssl.h"

#include <limits.h>
#include <openssl/evp.h>
#include <openssl/rand.h>
#include <stdint.h>
#include <string.h>

#include "common/log_internal.h"

// =============================================
// |                                           |
// |              System mode                  |
// |                                           |
// =============================================

static int openssl_system_bytes(PvdaRng* rng, void* buf, size_t n)
{
	(void)rng;
	uint8_t* p = buf;
	while (n > 0)
	{
		int len = n > INT_MAX ? INT_MAX : (int)n;
		if (RAND_bytes(p, len) != 1) return pvdai_log_print_error(PVDA_STATUS_RNG, "OpenSSL RAND_bytes failed");
		p += len;
		n -= (size_t)len;
	}
	return 0;
}

// =============================================
// |                                           |
// |          Seeded mode: AES-256-CTR         |
// |                                           |
// =============================================

// The keystream is the encryption of zeros: out = AES-CTR(0) = AES_key(IV), AES_key(IV + 1), ...
// The cipher context keeps the counter and the unused part of the current block between calls.
static int openssl_ctr_bytes(PvdaRng* rng, void* buf, size_t n)
{
	EVP_CIPHER_CTX* ctx = rng->state;
	uint8_t* p          = buf;
	memset(p, 0, n);
	while (n > 0)
	{
		int len  = n > (INT_MAX / 2) ? (INT_MAX / 2) : (int)n;
		int outl = 0;
		if (EVP_EncryptUpdate(ctx, p, &outl, p, len) != 1 || outl != len)
			return pvdai_log_print_error(PVDA_STATUS_RNG, "OpenSSL AES-256-CTR keystream generation failed");
		p += len;
		n -= (size_t)len;
	}
	return 0;
}

static void openssl_ctr_delete(void* state) { EVP_CIPHER_CTX_free(state); }

// =============================================
// |                                           |
// |              Init                         |
// |                                           |
// =============================================

int pvdai_rng_openssl_init(PvdaRng* rng, const PvdaSeed* seed)
{
	if (!seed)
	{
		rng->vt.bytes = openssl_system_bytes;
		return 0;
	}

	EVP_CIPHER_CTX* ctx = EVP_CIPHER_CTX_new();
	if (!ctx) return pvdai_log_print_error(PVDA_STATUS_ALLOC, "OpenSSL cipher context allocation failed");

	// Seed conversion: the 32 seed bytes are the AES-256 key, the counter block starts at 0.
	static const uint8_t iv[16] = {0};
	if (EVP_EncryptInit_ex(ctx, EVP_aes_256_ctr(), NULL, seed->bytes, iv) != 1)
	{
		EVP_CIPHER_CTX_free(ctx);
		return pvdai_log_print_error(PVDA_STATUS_RNG, "OpenSSL AES-256-CTR initialization failed");
	}

	rng->state         = ctx;
	rng->vt.bytes      = openssl_ctr_bytes;
	rng->vt.free_state = openssl_ctr_delete;
	return 0;
}
