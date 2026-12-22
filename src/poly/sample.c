#include "pvda/poly/sample.h"

#include <math.h>
#include <stdint.h>
#include <stdlib.h>
#include <string.h>

#include "adapter/backend_internal.h"
#include "common/compat_internal.h"
#include "common/error_internal.h"
#include "common/log_internal.h"
#include "pvda/common/status.h"
#include "pvda/poly/biv.h"
#include "pvda/poly/univ.h"

int pvda_znx_sample_uniform_pow2(PvdaRng* rng, PvdaZnx* res, uint64_t nb_bits)
{
	return pvda_rng_sample_uniform_pow2(rng, res->ptr, res->nn, nb_bits);
}

int pvda_znx_sample_uniform(PvdaRng* rng, PvdaZnx* res, int64_t low, int64_t high)
{
	return pvda_rng_sample_uniform(rng, res->ptr, res->nn, low, high);
}

int pvda_znx_sample_binary(PvdaRng* rng, PvdaZnx* res) { return pvda_rng_sample_binary(rng, res->ptr, res->nn); }

int pvda_znx_sample_ternary(PvdaRng* rng, PvdaZnx* res)
{
	return pvda_rng_sample_uniform(rng, res->ptr, res->nn, -1, 1);
}

int pvda_znx_sample_binomial(PvdaRng* rng, PvdaZnx* res, uint64_t eta)
{
	return pvda_rng_sample_binomial(rng, res->ptr, res->nn, eta);
}

// Samples are drawn in chunks so that the temporary buffer stays small for large n.
#define NORMAL_CHUNK 1024

int pvda_znx_sample_normal(PvdaRng* rng, PvdaZnx* res, double sigma)
{
	PvdaStatus status = PVDA_STATUS_OK;
	double tmp[NORMAL_CHUNK];
	for (uint64_t i = 0; i < res->nn; i += NORMAL_CHUNK)
	{
		uint64_t len = res->nn - i < NORMAL_CHUNK ? res->nn - i : NORMAL_CHUNK;
		PVDA_TRY(pvda_rng_sample_normal(rng, tmp, len, 0.0, sigma));
		for (uint64_t j = 0; j < len; ++j)
		{
			double r = round(tmp[j]);
			// [-2^63, 2^63) is exactly representable in double
			if (!(r >= -0x1p63 && r < 0x1p63))
				PVDA_FAIL(PVDA_STATUS_INVALID_ARGUMENT, "normal sample does not fit in an int64_t");
			res->ptr[i + j] = (int64_t)r;
		}
	}
cleanup:
	pvdai_mem_zero_secure(tmp, sizeof(tmp));
	return status;
}

int pvda_znx_mp_sample_uniform(PvdaRng* rng, PvdaZnxMp* res)
{
	return pvda_rng_sample_bytes(rng, res->ptr, res->nn * res->nb_words * sizeof(uint64_t));
}

int pvda_rnx_sample_uniform(PvdaRng* rng, PvdaRnx* res, double low, double high)
{
	PvdaStatus status = PVDA_STATUS_OK;
	if (!isfinite(low) || !isfinite(high) || !(low < high))
		PVDA_FAIL(PVDA_STATUS_INVALID_ARGUMENT, "pvda_rnx_sample_uniform: low and high must be finite with low < high");
	// The 53 random bits of each sample are drawn as 64-bit words in res itself, then converted in place.
	PVDA_TRY(pvda_rng_sample_bytes(rng, res->ptr, res->nn * sizeof(double)));
	for (uint64_t i = 0; i < res->nn; ++i)
	{
		uint64_t w;
		memcpy(&w, res->ptr + i, sizeof(w));
		double u    = (double)(w >> 11) * 0x1p-53;  // [0, 1)
		double v    = low + (high - low) * u;
		res->ptr[i] = v < high ? v : low;  // guard against rounding up to high
	}
cleanup:
	return status;
}

int pvda_rnx_sample_normal(PvdaRng* rng, PvdaRnx* res, double mu, double sigma)
{
	return pvda_rng_sample_normal(rng, res->ptr, res->nn, mu, sigma);
}

int pvda_tnx_sample_uniform(PvdaRng* rng, PvdaTnx* res)
{
	return pvda_rng_sample_bytes(rng, res->ptr, res->nn * sizeof(uint64_t));
}

int pvda_tnx_sample_normal(PvdaRng* rng, PvdaTnx* res, double sigma)
{
	PvdaStatus status = PVDA_STATUS_OK;
	double tmp[NORMAL_CHUNK];
	for (uint64_t i = 0; i < res->nn; i += NORMAL_CHUNK)
	{
		uint64_t len = res->nn - i < NORMAL_CHUNK ? res->nn - i : NORMAL_CHUNK;
		PVDA_TRY(pvda_rng_sample_normal(rng, tmp, len, 0.0, sigma));
		for (uint64_t j = 0; j < len; ++j)
		{
			// Reduce mod 1 into [-1/2, 1/2], then scale to 2^64 and round
			double r = tmp[j] - round(tmp[j]);
			double d = round(ldexp(r, 64));  // in [-2^63, 2^63]
			if (d >= 0x1p63) d -= 0x1p64;    // 1/2 == -1/2 mod 1
			res->ptr[i + j] = (uint64_t)(int64_t)d;
		}
	}
cleanup:
	pvdai_mem_zero_secure(tmp, sizeof(tmp));
	return status;
}

static int check_biv(const PvdaBivView* v)
{
	if (v->nb_limbs == 0 || v->nn == 0 || v->nb_limbs > SIZE_MAX / sizeof(int64_t) / v->nn)
		return pvdai_log_print_error(PVDA_STATUS_INVALID_ARGUMENT, "bivariate size out of range");
	return 0;
}

int pvda_biv_sample_uniform_pow2(const PvdaBackend* be, PvdaRng* rng, const PvdaBivView* res, uint64_t nb_bits)
{
	PvdaStatus status = PVDA_STATUS_OK;
	int64_t* buf      = NULL;
	PVDA_TRY(check_biv(res));
	buf = malloc(res->nb_limbs * res->nn * sizeof(int64_t));
	PVDA_TRY_ALLOC(buf);
	PVDA_TRY(pvda_rng_sample_uniform_pow2(rng, buf, res->nb_limbs * res->nn, nb_bits));
	PVDA_TRY(pvdai_biv_load(be, res, buf));
cleanup:
	free(buf);
	return status;
}

int pvda_biv_sample_uniform(const PvdaBackend* be, PvdaRng* rng, const PvdaBivView* res)
{
	return pvda_biv_sample_uniform_pow2(be, rng, res, res->log2_base);
}

int pvda_biv_sample_normal(const PvdaBackend* be, PvdaRng* rng, const PvdaBivView* res, double sigma)
{
	PvdaStatus status = PVDA_STATUS_OK;
	PvdaRnx* e        = pvda_rnx_new(res->nn);
	PVDA_TRY_ALLOC(e);
	PVDA_TRY(pvda_rnx_sample_normal(rng, e, 0.0, sigma));
	PVDA_TRY(pvda_rnx_to_biv(be, res, e, 0));
cleanup:
	if (e) pvdai_mem_zero_secure(e->ptr, e->nn * sizeof(double));
	pvda_rnx_free(e);
	return status;
}

int pvda_biv_sample_binomial(const PvdaBackend* be, PvdaRng* rng, const PvdaBivView* res, uint64_t eta)
{
	PvdaStatus status = PVDA_STATUS_OK;
	int64_t* buf      = NULL;
	PVDA_TRY(check_biv(res));
	buf = calloc(res->nb_limbs * res->nn, sizeof(int64_t));
	PVDA_TRY_ALLOC(buf);
	PVDA_TRY(pvda_rng_sample_binomial(rng, buf + (res->nb_limbs - 1) * res->nn, res->nn, eta));
	PVDA_TRY(pvdai_biv_load(be, res, buf));
cleanup:
	if (buf) pvdai_mem_zero_secure(buf, res->nb_limbs * res->nn * sizeof(int64_t));
	free(buf);
	return status;
}

int pvda_biv_dft_sample_uniform_pow2(const PvdaBackend* be, PvdaRng* rng, PvdaBivDft* res, uint64_t size,
                                     uint64_t nb_bits)
{
	PvdaStatus status = PVDA_STATUS_OK;
	PvdaBiv* tmp      = pvda_biv_new(be, size, 1);
	PVDA_TRY_ALLOC(tmp);
	PVDA_TRY(pvda_biv_sample_uniform_pow2(be, rng, &tmp->v, nb_bits));
	PVDA_TRY(pvdai_biv_coef_to_dft(be, res, &tmp->v, size));
cleanup:
	pvda_biv_free(tmp);
	return status;
}

// =============================================
// |                                           |
// |                   Noise                   |
// |                                           |
// =============================================

/** @brief The integer parameter of a noise at a precision of 2^-precision_bits: bits, range or binomial n. */
static int noise_parameter(const PvdaNoise* noise, uint64_t precision_bits, double* rescaled, uint64_t* param)
{
	if (!isfinite(noise->sigma) || noise->sigma < 0)
		return pvdai_log_print_error(PVDA_STATUS_INVALID_ARGUMENT, "noise sigma must be finite and non-negative");
	*rescaled = ldexp(noise->sigma, (int)precision_bits);
	*param    = 0;
	if (noise->sigma == 0) return 0;
	if (*rescaled > 0x1p63) return pvdai_log_print_error(PVDA_STATUS_INVALID_ARGUMENT, "noise too big for its limb");
	if (*rescaled < 1) return pvdai_log_print_error(PVDA_STATUS_INVALID_ARGUMENT, "noise too small for its limb");
	switch (noise->type)
	{
		case PVDA_NOISE_UNIFORM_POW2:
			*param = (uint64_t)ceil(log2(sqrt(3.0) * *rescaled));
			return 0;
		case PVDA_NOISE_UNIFORM:
			// Uniform on [-B, B] has variance B(B+1)/3 ~ B^2/3
			if (sqrt(3.0) * *rescaled >= 0x1p63)
				return pvdai_log_print_error(PVDA_STATUS_INVALID_ARGUMENT, "noise too big for its limb");
			*param = (uint64_t)llround(sqrt(3.0) * *rescaled);
			return 0;
		case PVDA_NOISE_BINOMIAL: {
			// Centered binomial B(n, 1/2) - n/2 has variance n/4, with n even
			double n = 4.0 * *rescaled * *rescaled;
			if (n > 0x1p30)
				return pvdai_log_print_error(PVDA_STATUS_INVALID_ARGUMENT,
				                             "noise too big for binomial sampling (n > 2^30), use PVDA_NOISE_NORMAL");
			*param = 2 * (uint64_t)ceil(n / 2.0);
			return 0;
		}
		case PVDA_NOISE_NORMAL:
			return 0;
	}
	return pvdai_log_print_error(PVDA_STATUS_INVALID_ARGUMENT, "unknown noise type");
}

int pvda_biv_sample_noise(const PvdaBackend* be, PvdaRng* rng, const PvdaBivView* res, const PvdaNoise* noise)
{
	PvdaStatus status = PVDA_STATUS_OK;
	int64_t* buf      = NULL;
	double rescaled   = 0;
	uint64_t param    = 0;
	PVDA_TRY(check_biv(res));
	PVDA_TRY(noise_parameter(noise, res->log2_base * res->nb_limbs, &rescaled, &param));
	buf = calloc(res->nb_limbs * res->nn, sizeof(int64_t));
	PVDA_TRY_ALLOC(buf);

	PvdaZnx last = {.nn = res->nn, .ptr = buf + (res->nb_limbs - 1) * res->nn};
	if (noise->sigma == 0)
		pvdai_log_print(PVDA_LOG_WARN, "Using noise with standard deviation 0");
	else if (noise->type == PVDA_NOISE_UNIFORM_POW2)
		PVDA_TRY(pvda_znx_sample_uniform_pow2(rng, &last, param));
	else if (noise->type == PVDA_NOISE_UNIFORM)
		PVDA_TRY(pvda_znx_sample_uniform(rng, &last, -(int64_t)param, (int64_t)param));
	else if (noise->type == PVDA_NOISE_BINOMIAL)
		PVDA_TRY(pvda_znx_sample_binomial(rng, &last, param / 2));
	else
		PVDA_TRY(pvda_znx_sample_normal(rng, &last, rescaled));
	PVDA_TRY(pvdai_biv_load(be, res, buf));

cleanup:
	// The noise of a ciphertext gives a linear equation in the secret key
	if (buf) pvdai_mem_zero_secure(buf, res->nb_limbs * res->nn * sizeof(int64_t));
	free(buf);
	return status;
}

double pvda_noise_get_stdev(const PvdaNoise* noise, uint64_t precision_bits)
{
	double rescaled = 0;
	uint64_t param  = 0;
	if (noise_parameter(noise, precision_bits, &rescaled, &param) < 0) return NAN;
	if (noise->sigma == 0) return 0;
	switch (noise->type)
	{
		case PVDA_NOISE_UNIFORM: {
			double b = (double)param;
			return ldexp(sqrt(b * (b + 1.0) / 3.0), -(int)precision_bits);
		}
		case PVDA_NOISE_BINOMIAL:
			return ldexp(0.5 * sqrt((double)param), -(int)precision_bits);
		case PVDA_NOISE_NORMAL:
			return noise->sigma;
		default:
			return NAN;
	}
}
