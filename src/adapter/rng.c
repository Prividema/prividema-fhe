#include "pvda/adapter/rng.h"

#include <stdlib.h>

#include "adapter/impls/rng_cpu.h"
#include "adapter/rng_private.h"
#include "common/compat_internal.h"
#include "common/log_internal.h"
#ifdef PVDA_OPENSSL_BACKEND
#include "adapter/impls/rng_openssl.h"
#endif

// =============================================
// |                                           |
// |              Configuration                |
// |                                           |
// =============================================

int pvda_rng_is_available(PvdaRngType type)
{
	switch (type)
	{
		case PVDA_RNG_CPU:
			return 1;
		case PVDA_RNG_OPENSSL:
#ifdef PVDA_OPENSSL_BACKEND
			return 1;
#else
			return 0;
#endif
	}
	return 0;
}

PvdaRngType pvda_rng_get_default_type(void)
{
	return pvda_rng_is_available(PVDA_RNG_OPENSSL) ? PVDA_RNG_OPENSSL : PVDA_RNG_CPU;
}

int pvda_seed_sample(PvdaSeed* seed)
{
	if (pvdai_os_sample_bytes(seed->bytes, PVDA_SEED_BYTES) != 0)
		return pvdai_log_print_error(PVDA_STATUS_RNG, "the operating system's random source failed");
	return 0;
}

// =============================================
// |                                           |
// |              Creation                     |
// |                                           |
// =============================================

PvdaRng* pvda_rng_new(PvdaRngType type, const PvdaSeed* seed)
{
	if (!pvda_rng_is_available(type))
	{
		pvdai_log_print(PVDA_LOG_ERROR, "Requested RNG is not available in this build");
		return NULL;
	}

	PvdaRng* rng = calloc(1, sizeof(PvdaRng));
	if (!rng)
	{
		pvdai_log_print_error(PVDA_STATUS_ALLOC, "%s", "RNG allocation failed");
		return NULL;
	}
	rng->type   = type;
	rng->seeded = seed != NULL;
	pvdai_rng_init_generic(&rng->vt);

	int status = -1;
	switch (type)
	{
		case PVDA_RNG_CPU:
			status = pvdai_rng_cpu_init(rng, seed);
			break;
		case PVDA_RNG_OPENSSL:
#ifdef PVDA_OPENSSL_BACKEND
			status = pvdai_rng_openssl_init(rng, seed);
#endif
			break;
	}
	if (status < 0 || !rng->vt.bytes)
	{
		pvdai_log_print(PVDA_LOG_ERROR, "RNG initialization failed");
		pvda_rng_free(rng);
		return NULL;
	}
	return rng;
}

void pvda_rng_free(PvdaRng* rng)
{
	if (!rng) return;
	if (rng->vt.free_state) rng->vt.free_state(rng->state);
	free(rng);
}

PvdaRngType pvda_rng_get_type(const PvdaRng* rng) { return rng->type; }

int pvda_rng_is_seeded(const PvdaRng* rng) { return rng->seeded; }

// =============================================
// |                                           |
// |              Distributions                |
// |                                           |
// =============================================

int pvda_rng_sample_bytes(PvdaRng* rng, void* buf, size_t n) { return rng->vt.bytes(rng, buf, n); }

int pvda_rng_sample_uniform_pow2(PvdaRng* rng, int64_t* res, uint64_t n, uint64_t nb_bits)
{
	return rng->vt.uniform_pow2(rng, res, n, nb_bits);
}

int pvda_rng_sample_uniform(PvdaRng* rng, int64_t* res, uint64_t n, int64_t low, int64_t high)
{
	return rng->vt.uniform(rng, res, n, low, high);
}

int pvda_rng_sample_binary(PvdaRng* rng, int64_t* res, uint64_t n) { return rng->vt.binary(rng, res, n); }

int pvda_rng_sample_binomial(PvdaRng* rng, int64_t* res, uint64_t n, uint64_t eta)
{
	return rng->vt.binomial(rng, res, n, eta);
}

int pvda_rng_sample_normal(PvdaRng* rng, double* res, uint64_t n, double mu, double sigma)
{
	return rng->vt.normal(rng, res, n, mu, sigma);
}
