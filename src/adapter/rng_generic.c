#include <math.h>
#include <stdint.h>
#include <string.h>

#include "adapter/rng_private.h"
#include "common/compat_internal.h"
#include "common/error_internal.h"
#include "common/log_internal.h"
#include "common/math_internal.h"
#include "pvda/common/status.h"

// Returns the status of a failed call to the byte source.
#define TRY_BYTES(call)          \
	do                           \
	{                            \
		int st_ = (call);        \
		if (st_ < 0) return st_; \
	} while (0)

/**
 * @file rng_generic.c
 *
 * Distributions derived from the random bytes of any RNG implementation. They are used by every implementation
 * that does not provide its own version of a distribution.
 */

// Number of 64-bit words drawn at once from the backend by the samplers below.
#define RNG_CHUNK_WORDS 512

// =============================================
// |                                           |
// |              Bit stream                   |
// |                                           |
// =============================================

/** @brief Buffered stream of random 64-bit words, refilled RNG_CHUNK_WORDS at a time. */
typedef struct
{
	PvdaRng* rng;
	uint64_t buf[RNG_CHUNK_WORDS];
	size_t pos;
	size_t len;
} WordStream;

static inline void word_stream_init(WordStream* s, PvdaRng* rng)
{
	s->rng = rng;
	s->pos = 0;
	s->len = 0;
}

/** @brief Wipes the buffered words, from which secret keys and noise are derived. */
static inline void word_stream_clear(WordStream* s) { pvdai_mem_zero_secure(s->buf, sizeof(s->buf)); }

/**
 * @brief Next word of the stream. remaining_hint is the number of words the caller still expects to need: refills
 * draw at most that many words (and at most RNG_CHUNK_WORDS), so small requests do not consume a whole chunk.
 */
static inline int word_stream_next(WordStream* s, uint64_t remaining_hint, uint64_t* out)
{
	if (s->pos == s->len)
	{
		size_t len = remaining_hint < RNG_CHUNK_WORDS ? (size_t)remaining_hint : RNG_CHUNK_WORDS;
		if (len == 0) len = 1;
		TRY_BYTES(s->rng->vt.bytes(s->rng, s->buf, len * sizeof(uint64_t)));
		s->pos = 0;
		s->len = len;
	}
	*out = s->buf[s->pos++];
	return 0;
}

// =============================================
// |                                           |
// |              Uniform                      |
// |                                           |
// =============================================

static int generic_uniform_pow2_vec(PvdaRng* rng, int64_t* res, uint64_t n, uint64_t nb_bits)
{
	if (nb_bits == 0 || nb_bits > 64)
	{
		return pvdai_log_print_error(PVDA_STATUS_INVALID_ARGUMENT, "uniform_pow2: nb_bits must be in [1, 64]");
	}
	if (n == 0) return 0;
	TRY_BYTES(rng->vt.bytes(rng, res, n * sizeof(int64_t)));

	if (nb_bits < 64)
	{
		// Keep the nb_bits low bits, sign-extended: uniform in [-2^(nb_bits-1), 2^(nb_bits-1))
		int shift = 64 - (int)nb_bits;
		for (uint64_t i = 0; i < n; ++i) res[i] = (int64_t)((uint64_t)res[i] << shift) >> shift;
	}
	return 0;
}

static int generic_uniform_range_vec(PvdaRng* rng, int64_t* res, uint64_t n, int64_t low, int64_t high)
{
	if (low > high)
	{
		return pvdai_log_print_error(PVDA_STATUS_INVALID_ARGUMENT, "uniform_range: low must be <= high");
	}
	uint64_t delta = (uint64_t)high - (uint64_t)low;  // number of values - 1

	// Full range: every 64-bit word is a valid sample
	if (delta == UINT64_MAX) return rng->vt.bytes(rng, res, n * sizeof(int64_t));

	// Rejection sampling on the smallest power of 2 covering [0, delta]: acceptance probability > 1/2
	int bits      = delta == 0 ? 0 : 64 - pvdai_u64_count_leading_zeros(delta);
	uint64_t mask = bits == 64 ? UINT64_MAX : (1ULL << bits) - 1;

	PvdaStatus status = PVDA_STATUS_OK;
	WordStream s;
	word_stream_init(&s, rng);
	for (uint64_t i = 0; i < n; ++i)
	{
		uint64_t w;
		do
		{
			PVDA_TRY(word_stream_next(&s, n - i, &w));
			w &= mask;
		} while (w > delta);
		res[i] = (int64_t)((uint64_t)low + w);
	}
cleanup:
	word_stream_clear(&s);
	return status;
}

static int generic_binary_vec(PvdaRng* rng, int64_t* res, uint64_t n)
{
	PvdaStatus status = PVDA_STATUS_OK;
	WordStream s;
	word_stream_init(&s, rng);
	uint64_t w = 0;
	for (uint64_t i = 0; i < n; ++i)
	{
		if (i % 64 == 0) PVDA_TRY(word_stream_next(&s, (n - i + 63) / 64, &w));
		res[i] = (int64_t)(w & 1);
		w >>= 1;
	}
cleanup:
	word_stream_clear(&s);
	return status;
}

// =============================================
// |                                           |
// |              Binomial                     |
// |                                           |
// =============================================

/** @brief Number of ones among k fresh random bits of the stream. */
static inline int popcount_bits(WordStream* s, uint64_t k, uint64_t words_hint, uint64_t* out)
{
	uint64_t acc = 0;
	uint64_t w;
	while (k >= 64)
	{
		TRY_BYTES(word_stream_next(s, words_hint, &w));
		acc += (uint64_t)pvdai_u64_count_ones(w);
		k -= 64;
	}
	if (k)
	{
		TRY_BYTES(word_stream_next(s, words_hint, &w));
		acc += (uint64_t)pvdai_u64_count_ones(w & ((1ULL << k) - 1));
	}
	*out = acc;
	return 0;
}

static int generic_centered_binomial_vec(PvdaRng* rng, int64_t* res, uint64_t n, uint64_t eta)
{
	if (eta > (uint64_t)INT64_MAX)
	{
		return pvdai_log_print_error(PVDA_STATUS_INVALID_ARGUMENT, "centered_binomial: eta too large");
	}
	if (eta == 0)
	{
		memset(res, 0, n * sizeof(int64_t));
		return 0;
	}

	uint64_t words_per_sample = 2 * ((eta + 63) / 64);
	PvdaStatus status         = PVDA_STATUS_OK;
	WordStream s;
	word_stream_init(&s, rng);
	for (uint64_t i = 0; i < n; ++i)
	{
		uint64_t hint = (n - i) * words_per_sample;
		uint64_t a, b;
		PVDA_TRY(popcount_bits(&s, eta, hint, &a));
		PVDA_TRY(popcount_bits(&s, eta, hint, &b));
		res[i] = (int64_t)a - (int64_t)b;
	}
cleanup:
	word_stream_clear(&s);
	return status;
}

// =============================================
// |                                           |
// |              Normal                       |
// |                                           |
// =============================================

static int generic_normal_vec(PvdaRng* rng, double* res, uint64_t n, double mu, double sigma)
{
	if (!isfinite(mu) || !isfinite(sigma) || sigma < 0)
	{
		return pvdai_log_print_error(PVDA_STATUS_INVALID_ARGUMENT,
		                             "normal: mu and sigma must be finite and sigma >= 0");
	}

	// Box-Muller: two uniforms give two independent standard normal samples.
	PvdaStatus status = PVDA_STATUS_OK;
	WordStream s;
	word_stream_init(&s, rng);
	for (uint64_t i = 0; i < n; i += 2)
	{
		uint64_t w1, w2;
		uint64_t hint = n - i + 1;
		PVDA_TRY(word_stream_next(&s, hint, &w1));
		PVDA_TRY(word_stream_next(&s, hint, &w2));

		double u1 = (double)((w1 >> 11) + 1) * 0x1p-53;  // (0, 1]: log(u1) is finite
		double u2 = (double)(w2 >> 11) * 0x1p-53;        // [0, 1)

		double r     = sqrt(-2.0 * log(u1));
		double theta = 2.0 * PVDA_PI * u2;

		res[i] = mu + sigma * r * cos(theta);
		if (i + 1 < n) res[i + 1] = mu + sigma * r * sin(theta);
	}
cleanup:
	word_stream_clear(&s);
	return status;
}

void pvdai_rng_init_generic(PvdaRngVirtualTable* vt)
{
	vt->uniform_pow2 = generic_uniform_pow2_vec;
	vt->uniform      = generic_uniform_range_vec;
	vt->binary       = generic_binary_vec;
	vt->binomial     = generic_centered_binomial_vec;
	vt->normal       = generic_normal_vec;
}
