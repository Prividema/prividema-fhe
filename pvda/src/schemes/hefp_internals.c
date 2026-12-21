
#include <assert.h>
#include <math.h>
#include <stdint.h>
#include <stdlib.h>
#include <string.h>

#include "backend.h"
#include "backend_private.h"
#include "math_utils.h"
#include "pvda_complex.h"
#include "utils.h"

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
		PvdaComplex sum  = pvda_complex(0, 0);
		uint64_t pw      = 1;
		uint64_t pw_mask = 2 * n - 1;
		for (uint64_t j = 0; j < n / 2; ++j)
		{
			double theta = (double)(pw * i) * PVDA_PI / (double)n;
			sum          = pvda_complex_add(sum, pvda_complex_mul(pvda_complex_expi(-theta), in[j]));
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
void complex_bitrev(PvdaComplex* inout, uint64_t n)
{
	int64_t j = 0;
	for (int64_t i = 1; i < n; ++i)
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

int hefp_encode_ifft(const PvdaBackend* module, PvdaComplex* inout, uint64_t slots)
{
	// Adapted from Lattigo's SpecialFFTDouble
	assert(slots >= 2);
	uint64_t k = slots;

	uint64_t log2k = next_pow2_log(k);
	uint64_t nn    = module->pvda_fft_data->nn;
	uint64_t log2n = next_pow2_log(2 * nn);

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

				v1 = pvda_complex_add(inout[p], inout[p + half_lvl_len]);

				uint64_t root_idx = module->pvda_fft_data->rotation_group[j] & mask;
				root_idx          = (quad_lvl_len - root_idx) << log_gap;
				root              = module->pvda_fft_data->roots[root_idx];
				v2                = pvda_complex_mul(pvda_complex_sub(inout[p], inout[p + half_lvl_len]), root);

				inout[p]                = v1;
				inout[p + half_lvl_len] = v2;
			}
		}
	}

	for (uint64_t i = 0; i < slots; ++i)
	{
		inout[i] = pvda_complex_div_real(inout[i], (double)slots);
	}

	complex_bitrev(inout, slots);

	return 0;
}

int hefp_decode_fft(const PvdaBackend* module, PvdaComplex* inout, uint64_t slots)
{
	// Adapted from Lattigo's SpecialFFTDouble
	assert(slots >= 2);
	uint64_t k = slots;

	uint64_t log2k = next_pow2_log(k);
	uint64_t nn    = module->pvda_fft_data->nn;
	uint64_t log2n = next_pow2_log(2 * nn);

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

				uint64_t root_idx = module->pvda_fft_data->rotation_group[j] & mask;
				root_idx          = root_idx << log_gap;
				root              = module->pvda_fft_data->roots[root_idx];

				v1                      = inout[p];
				v2                      = pvda_complex_mul(inout[p + half_lvl_len], root);
				inout[p]                = pvda_complex_add(v1, v2);
				inout[p + half_lvl_len] = pvda_complex_sub(v1, v2);
			}
		}
	}

	return 0;
}

int hefp_encode_internal(const PvdaBackend* module, double* out, uint64_t slots, PvdaComplex* in, int inplace)
{
	int status = -1;
	if (!inplace)
	{
		PvdaComplex* tmp = calloc(slots, sizeof(PvdaComplex));
		if (!tmp)
		{
			log_message(LOG_ERROR, "Memory allocation failed in not-inplace HE Fixed Point encoding");
			return -1;
		}
		memcpy(tmp, in, slots * sizeof(PvdaComplex));
		in = tmp;
	}

	hefp_encode_ifft(module, in, slots);

	for (int i = 0; i < slots; ++i)
	{
		out[i]         = in[i].re;
		out[i + slots] = in[i].im;
	}
	status = 0;
cleanup:
	if (!inplace)
	{
		free(in);
	}
	return 0;
}

int hefp_decode_internal(const PvdaBackend* module, PvdaComplex* out, uint64_t slots, double* in)
{
	int status = -1;
	for (int i = 0; i < slots; ++i)
	{
		out[i] = pvda_complex(in[i], in[i + slots]);
	}

	hefp_decode_fft(module, out, slots);

	status = 0;
cleanup:
	return 0;
}

void hefp_decode_slow_internal(PvdaComplex* out, uint64_t n, double* in)
{
	uint64_t pw      = 1;
	uint64_t pw_mask = 2 * n - 1;
	for (uint64_t j = 0; j < n / 2; ++j)
	{
		PvdaComplex root = pvda_complex_expi((double)pw * PVDA_PI / (double)n);
		PvdaComplex sum  = pvda_complex(0, 0);
		for (int64_t i = (int64_t)n - 1; i >= 0; --i)
		{
			sum = pvda_complex_mul(sum, root);
			sum.re += in[i];
		}
		out[j] = sum;
		pw *= 5;
		pw &= pw_mask;
	}
}
