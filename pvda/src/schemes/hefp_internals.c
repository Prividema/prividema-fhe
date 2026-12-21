
#include <assert.h>
#include <math.h>
#include <stdint.h>
#include <stdlib.h>
#include <string.h>

#include "common/complex_internal.h"
#include "common/error_internal.h"
#include "common/log_internal.h"
#include "common/math_internal.h"
#include "hefp_private.h"
#include "pvda/adapter/backend.h"

/**
 * @brief Slow hefp encoding function
 *
 * Encoding function for HEFixedPoint that does not use the fast-fourier transform algorithm
 * (complexity n log n) nor precomputed roots of unity, but rather uses the
 * textbook definition of HEFP encoding.
 * Only supports number of slots = degree of polynomial / 2
 * Intended for testing that the FFT-based functions give the same results
 *
 * @param out An output n-length double vector
 * @param n The degree of the resulting polynomial or equivalently twice the number
 *          of complex input slots
 * @param in vector of n/2 complex values
 *
 */
void hefp_encode_slow_internal(double* out, uint64_t n, PvdaComplex* in)
{
	for (uint64_t i = 0; i < n; ++i)
	{
		PvdaComplex sum  = (PvdaComplex){0, 0};
		uint64_t pw      = 1;
		uint64_t pw_mask = 2 * n - 1;
		for (uint64_t j = 0; j < n / 2; ++j)
		{
			double theta = (double)(pw * i) * PVDA_PI / (double)n;
			sum          = pvdai_complex_add(sum, pvdai_complex_mul(pvdai_complex_get_unit(-theta), in[j]));
			pw *= 5;
			pw &= pw_mask;
		}
		out[i] = 2.0 / n * sum.re;
	}
}

/**
 * @brief Performs an in-place bit-reversal of complex values in a vector of length n
 *
 * @param inout Vector of length n that is bit-reversed in-place
 * @param n     length of said vector
 */
static void complex_bitrev(PvdaComplex* inout, uint64_t n)
{
	uint64_t j = 0;
	for (uint64_t i = 1; i < n; ++i)
	{
		uint64_t bit = n >> 1;

		while (j >= bit)
		{
			j -= bit;
			bit >>= 1;
		}

		j += bit;

		if (i < j)
		{
			PvdaComplex tmp = inout[i];
			inout[i]        = inout[j];
			inout[j]        = tmp;
		}
	}
}

// =============================================
// |                                           |
// |              FFT tables                   |
// |                                           |
// =============================================

// Powers of the primitive 2N-th root of unity exp(i * pi / N), and the rotation group 5^j mod 2N.
typedef struct hefp_tables
{
	uint64_t nn;
	PvdaComplex* roots;  ///< 2N + 1 powers
	uint64_t* group;     ///< N powers of 5
} HefpTables;

static void tables_free(HefpTables* tb)
{
	free(tb->roots);
	free(tb->group);
}

static int tables_init(HefpTables* tb, uint64_t nn)
{
	tb->nn    = nn;
	tb->roots = malloc((2 * nn + 1) * sizeof(PvdaComplex));
	tb->group = malloc(nn * sizeof(uint64_t));
	if (!tb->roots || !tb->group)
	{
		tables_free(tb);
		return pvdai_log_print_error(PVDA_STATUS_ALLOC, "Memory allocation failed for the HE Fixed Point FFT tables");
	}

	PvdaComplex r = pvdai_complex_get_unit(PVDA_PI / (double)nn);
	PvdaComplex v = (PvdaComplex){1, 0};
	for (uint64_t i = 0; i < 2 * nn + 1; ++i)
	{
		tb->roots[i] = v;
		v            = pvdai_complex_mul(v, r);
	}

	uint64_t g = 1;
	for (uint64_t i = 0; i < nn; ++i)
	{
		tb->group[i] = g;
		g            = (g * 5) & (2 * nn - 1);
	}
	return 0;
}

static void encode_ifft(const HefpTables* tb, PvdaComplex* inout, uint64_t slots)
{
	// Adapted from Lattigo's SpecialFFTDouble
	assert(slots >= 2);
	uint64_t k = slots;

	uint64_t log2k = pvdai_u64_get_log2_ceil(k);
	uint64_t nn    = tb->nn;
	uint64_t log2n = pvdai_u64_get_log2_ceil(2 * nn);

	for (uint64_t lvl = log2k; lvl > 0; --lvl)
	{
		uint64_t lvl_len      = 1 << lvl;
		uint64_t half_lvl_len = lvl_len >> 1;
		uint64_t quad_lvl_len = lvl_len << 2;
		uint64_t log_gap      = log2n - 2 - lvl;
		uint64_t mask         = quad_lvl_len - 1;

		for (uint64_t i = 0; i < k; i += lvl_len)
		{
			for (uint64_t j = 0; j < half_lvl_len; ++j)
			{
				uint64_t p = i + j;
				PvdaComplex v1, v2;
				PvdaComplex root;

				v1 = pvdai_complex_add(inout[p], inout[p + half_lvl_len]);

				uint64_t root_idx = tb->group[j] & mask;
				root_idx          = (quad_lvl_len - root_idx) << log_gap;
				root              = tb->roots[root_idx];
				v2                = pvdai_complex_mul(pvdai_complex_sub(inout[p], inout[p + half_lvl_len]), root);

				inout[p]                = v1;
				inout[p + half_lvl_len] = v2;
			}
		}
	}

	for (uint64_t i = 0; i < slots; ++i)
	{
		inout[i] = pvdai_complex_div_scalar(inout[i], (double)slots);
	}

	complex_bitrev(inout, slots);
}

static void decode_fft(const HefpTables* tb, PvdaComplex* inout, uint64_t slots)
{
	// Adapted from Lattigo's SpecialFFTDouble
	assert(slots >= 2);
	uint64_t k = slots;

	uint64_t log2k = pvdai_u64_get_log2_ceil(k);
	uint64_t nn    = tb->nn;
	uint64_t log2n = pvdai_u64_get_log2_ceil(2 * nn);

	complex_bitrev(inout, slots);

	for (uint64_t lvl = 1; lvl <= log2k; ++lvl)
	{
		uint64_t lvl_len      = 1 << lvl;
		uint64_t half_lvl_len = lvl_len >> 1;
		uint64_t quad_lvl_len = lvl_len << 2;
		uint64_t log_gap      = log2n - 2 - lvl;
		uint64_t mask         = quad_lvl_len - 1;

		for (uint64_t i = 0; i < k; i += lvl_len)
		{
			for (uint64_t j = 0; j < half_lvl_len; ++j)
			{
				uint64_t p = i + j;
				PvdaComplex v1, v2;
				PvdaComplex root;

				uint64_t root_idx = tb->group[j] & mask;
				root_idx          = root_idx << log_gap;
				root              = tb->roots[root_idx];

				v1                      = inout[p];
				v2                      = pvdai_complex_mul(inout[p + half_lvl_len], root);
				inout[p]                = pvdai_complex_add(v1, v2);
				inout[p + half_lvl_len] = pvdai_complex_sub(v1, v2);
			}
		}
	}
}

int hefp_decode_fft(const PvdaBackend* module, PvdaComplex* inout, uint64_t slots)
{
	HefpTables tb;
	if (tables_init(&tb, pvda_backend_get_nn(module)) < 0) return -1;
	decode_fft(&tb, inout, slots);
	tables_free(&tb);
	return 0;
}

int hefp_encode_internal(const PvdaBackend* module, double* out, uint64_t slots, PvdaComplex* in, int inplace)
{
	if (!inplace)
	{
		PvdaComplex* tmp = calloc(slots, sizeof(PvdaComplex));
		if (!tmp)
		{
			pvdai_log_print(PVDA_LOG_ERROR, "Memory allocation failed in not-inplace HE Fixed Point encoding");
			return -1;
		}
		memcpy(tmp, in, slots * sizeof(PvdaComplex));
		in = tmp;
	}

	HefpTables tb;
	int status = tables_init(&tb, pvda_backend_get_nn(module));
	if (status == 0)
	{
		encode_ifft(&tb, in, slots);
		tables_free(&tb);
		for (uint64_t i = 0; i < slots; ++i)
		{
			out[i]         = in[i].re;
			out[i + slots] = in[i].im;
		}
	}
	if (!inplace)
	{
		free(in);
	}
	return status;
}

int hefp_decode_internal(const PvdaBackend* module, PvdaComplex* out, uint64_t slots, double* in)
{
	for (uint64_t i = 0; i < slots; ++i)
	{
		out[i] = (PvdaComplex){in[i], in[i + slots]};
	}

	return hefp_decode_fft(module, out, slots);
}

void hefp_decode_slow_internal(PvdaComplex* out, uint64_t n, double* in)
{
	uint64_t pw      = 1;
	uint64_t pw_mask = 2 * n - 1;
	for (uint64_t j = 0; j < n / 2; ++j)
	{
		PvdaComplex root = pvdai_complex_get_unit((double)pw * PVDA_PI / (double)n);
		PvdaComplex sum  = (PvdaComplex){0, 0};
		for (int64_t i = (int64_t)n - 1; i >= 0; --i)
		{
			sum = pvdai_complex_mul(sum, root);
			sum.re += in[i];
		}
		out[j] = sum;
		pw *= 5;
		pw &= pw_mask;
	}
}
