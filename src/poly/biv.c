#include "pvda/poly/biv.h"

#include <assert.h>
#include <math.h>
#include <stdint.h>
#include <stdlib.h>
#include <string.h>

#include "adapter/backend_internal.h"
#include "common/compat_internal.h"
#include "common/error_internal.h"
#include "common/log_internal.h"
#include "common/math_internal.h"
#include "poly/poly_internal.h"
#include "pvda/common/status.h"

// =============================================
// |                                           |
// |          Allocation and arithmetic        |
// |                                           |
// =============================================

PvdaBiv* pvda_biv_new(const PvdaBackend* be, uint64_t nb_limbs, uint64_t log2_base)
{
	if (!be || nb_limbs == 0 || log2_base == 0 || log2_base > 63) return NULL;
	PvdaBiv* a = malloc(sizeof(PvdaBiv));
	if (!a) return NULL;
	int64_t* ptr = pvdai_biv_mem_new(be, nb_limbs);
	if (!ptr)
	{
		free(a);
		return NULL;
	}
	uint64_t nn = pvda_backend_get_nn(be);
	a->v        = (PvdaBivView){
	    .backend = be, .nn = nn, .nb_limbs = nb_limbs, .log2_base = log2_base, .stride = (int64_t)nn, .ptr = ptr};
	return a;
}

void pvda_biv_free(PvdaBiv* a)
{
	if (!a) return;
	pvdai_biv_mem_free(a->v.backend, a->v.ptr);
	free(a);
}

void pvdai_biv_free_secure(PvdaBiv* a)
{
	if (!a) return;
	pvdai_biv_mem_free_secure(a->v.backend, a->v.ptr, a->v.nb_limbs);
	free(a);
}

int pvda_biv_copy(const PvdaBackend* be, const PvdaBivView* res, const PvdaBivView* a)
{
	return pvdai_biv_copy(be, res, a);
}

int pvda_biv_zero(const PvdaBackend* be, const PvdaBivView* res) { return pvdai_biv_zero(be, res); }

int pvda_biv_load(const PvdaBackend* be, const PvdaBivView* res, const int64_t* src)
{
	return pvdai_biv_load(be, res, src);
}

int pvda_biv_store(const PvdaBackend* be, int64_t* dst, const PvdaBivView* a) { return pvdai_biv_store(be, dst, a); }

int pvda_biv_add(const PvdaBackend* be, const PvdaBivView* res, const PvdaBivView* a, const PvdaBivView* b)
{
	return pvdai_biv_add(be, res, a, b);
}

int pvda_biv_sub(const PvdaBackend* be, const PvdaBivView* res, const PvdaBivView* a, const PvdaBivView* b)
{
	return pvdai_biv_sub(be, res, a, b);
}

int pvda_biv_neg(const PvdaBackend* be, const PvdaBivView* res, const PvdaBivView* a)
{
	return pvdai_biv_neg(be, res, a);
}

int pvda_biv_automorphism(const PvdaBackend* be, const PvdaBivView* res, const PvdaBivView* a, int64_t p)
{
	return pvdai_biv_automorphism(be, res, a, p);
}

int pvda_biv_rotate(const PvdaBackend* be, const PvdaBivView* res, const PvdaBivView* a, int64_t p)
{
	return pvdai_biv_rotate(be, res, a, p);
}

int pvda_biv_normalize(const PvdaBackend* be, const PvdaBivView* res, const PvdaBivView* a)
{
	if (res->log2_base != a->log2_base)
		return pvdai_log_print_error(PVDA_STATUS_INVALID_ARGUMENT, "pvda_biv_normalize: the bases differ");
	return pvdai_biv_normalize(be, res->log2_base, res, a, NULL);
}

// =============================================
// |                                           |
// |             Host staging buffers          |
// |                                           |
// =============================================

// Conversions compute in a host buffer of nb_limbs limbs of nn coefficients (stride nn), then load it into the
// backend memory of the view, or store the view into it first.

/** @brief Bounds the offsets of the conversions, so that bit positions fit in an int. */
static int check_bit_offset(int64_t bit_offset)
{
	if (bit_offset < -(INT64_C(1) << 30) || bit_offset > (INT64_C(1) << 30))
		return pvdai_log_print_error(PVDA_STATUS_INVALID_ARGUMENT,
		                             "biv: the bit offset exceeds 2^30 in absolute value");
	return PVDA_STATUS_OK;
}

static int check_univ(const PvdaBivView* v, uint64_t nn)
{
	if (v->nn != nn) return pvdai_log_print_error(PVDA_STATUS_SIZE_MISMATCH, "univariate and bivariate sizes differ");
	if (v->log2_base == 0 || v->log2_base > 63)
		return pvdai_log_print_error(PVDA_STATUS_INVALID_ARGUMENT, "bivariate base out of range");
	if (v->nb_limbs == 0 || v->nn == 0 || v->nb_limbs > SIZE_MAX / sizeof(int64_t) / v->nn)
		return pvdai_log_print_error(PVDA_STATUS_INVALID_ARGUMENT, "bivariate size out of range");
	return 0;
}

static int64_t* new_host_buffer(const PvdaBivView* v)
{
	int64_t* buf = calloc(v->nb_limbs * v->nn, sizeof(int64_t));
	if (!buf) pvdai_log_print_error(PVDA_STATUS_ALLOC, "host buffer allocation failed");
	return buf;
}

/** @brief Wipes and frees a buffer from new_host_buffer(v), which can hold a secret key, noise or a decryption. */
static void free_host_buffer(int64_t* buf, const PvdaBivView* v)
{
	if (!buf) return;
	pvdai_mem_zero_secure(buf, v->nb_limbs * v->nn * sizeof(int64_t));
	free(buf);
}

// =============================================
// |                                           |
// |                Univ -> Biv                |
// |                                           |
// =============================================

/**
 * @brief Helper function to fetch bits from a value and put them in the LSB of the return
 *
 * @param num Input value from which to fetch bits
 * @param offset Position of the least significant bit to be fetched. E.g., to fetch the MSB
 *               of num we would have offset 63.
 * @param len Number of bits to fetch
 *
 * @return bits [offset:offset+len] of num in positions [0:len] of the return value, 0 elsewhere
 *
 */
static inline uint64_t select_bits(uint64_t num, uint64_t offset, uint64_t len)
{
	assert(offset <= 63);
	return (num >> offset) & ((1ULL << len) - 1);
}

/**
 * @brief Sign-extend to the full uint64_t from position offset, inverting sign if sgn is 1
 *
 * Intended for "casting" 2-complement values of offset + 1 bits into a full 64-bit word.
 *
 * @param num The input number
 * @param offset The MSB of num from which we want to sign-extend
 * @param sgn Whether to invert the sign of the result (1) or not (0)
 *            Values other than 0 and 1 are undefined
 *
 * @return The result of "casting a offset + 1 bit 2-complement int" to int64_t,
 *         and, if sgn is 1, negating it afterwards
 */
static inline int64_t sgn_ext(uint64_t num, uint64_t offset, int sgn)
{
	uint64_t shift_amt = 63 - offset;
	int64_t s          = ((int64_t)(num << shift_amt)) >> shift_amt;
	return ((s ^ -sgn) + sgn);
}

/**
 * Converts a sign-and-magnitude value tnx value (stnx_num) into a bivariate polynomial,
 * putting the LSB of the stnx value in the position of exponent 2^-lsb_pos
 *
 * @param stnx_num A sign-and-magnitude tnx number (thus, implicit exponent is 2^-63 and first bit is the sign)
 * @param lsb_pos Position where the LSB of stnx_num should be placed. One should use 63 if no shift is to be performed,
 * but both positive and negative values can be used to multiply/divide by powers of 2 while decomposing
 * @param dst The destination bivariate polynomial
 * @param dst_sl The stride between occurrences of different limbs of the coefficient being decomposed
 * @param kappa Bits per limb
 * @param l_a Number of limbs of dst
 *
 * @note Scalar (one coefficient at a time) variant, used by pvda_rnx_to_biv. See biv_decomp_internal_vec
 * for a newer vectorizable (and significantly faster) implementation with better documented internals.
 */
static inline void biv_decomp_internal(uint64_t stnx_num, int lsb_pos, int64_t* dst, int64_t dst_sl, int kappa, int l_a)
{
	int sgn = (stnx_num & (1ULL << 63)) != 0;  //retrieve sign
	stnx_num &= ((1ULL << 63) - 1);            //strip sign
	assert(!(stnx_num & (1ULL << 63)));

	assert(kappa <= 63);
	int last_l   = pvdai_i32_div_round_up(lsb_pos, kappa);
	int n_l      = pvdai_i32_div_round_up(63, kappa);
	int k_offset = last_l * kappa - lsb_pos;
	assert(k_offset >= 0 && k_offset < kappa);

	uint64_t mask = 0;

	// With 1-bit limbs, the digits are the bits of the magnitude: balanced digits -1 and 0 have no positive value.
	// sgn_ext reads the bit 1 as -1, which the opposite sign corrects.
	if (kappa == 1) sgn ^= 1;
	for (uint64_t i = 1; kappa > 1 && i <= (uint64_t)n_l && (i * kappa - 1 - k_offset) < 64; ++i)
	{
		mask += 1ULL << (i * kappa - 1 - k_offset);  //hope that the computer optimises this loop
	}

	// Add the mask and xor by it to do the conversion from [0, 2^K) to [-2^(K-1), 2^(K-1))
	// if we interpret each K bit group as a 2-complement K-long value
	stnx_num += mask;
	stnx_num ^= mask;

	// zero the limbs that are too insignificant with the lsb_pos provided
	for (int i = l_a - 1; i >= last_l; --i)
	{
		dst[i * dst_sl] = 0;
	}

	int min_i = last_l - l_a < 0 ? 0 : last_l - l_a;

	// The number of (potentially) non-zero limbs we have to write to is the minimum between:
	int max_limbs_due_depth = last_l;  // The number of limbs from most significant to the one containing lsb_pos

	int max_limbs_due_input_bits = pvdai_i32_div_round_up(
	    64 + k_offset, kappa);  // Number of limbs that the magnitude can have non-zero values for,
	// due to using (at most) 63 bits for the magnitude, one for the carry of the balanced digits, and the least
	// significant limb having its k_offset LSBs set to 0

	int nb_limbs_to_write =
	    max_limbs_due_depth < max_limbs_due_input_bits ? max_limbs_due_depth : max_limbs_due_input_bits;
	for (int i = min_i; i < nb_limbs_to_write; ++i)
	{
		uint64_t s;
		if (i == 0)
		{
			// For the least significant limb, take into account the rightmost bits that need to be set to 0 due to
			// lsb_pos/k_offset
			uint64_t stnxt_tmp = stnx_num << k_offset;
			s                  = select_bits(stnxt_tmp, 0, kappa);
		}
		else
		{
			s = select_bits(stnx_num, i * kappa - k_offset, kappa);
		}
		// Extend the K-bit 2-complement value (that the mask generated) into 64 bits,
		// and invert the sign if the input sign was negative
		// This step is what makes the output be in [-2^(K-1), 2^(K-1)] instead of [-2^(K-1), 2^(K-1))
		int64_t s2                     = sgn_ext(s, kappa - 1, sgn);
		dst[(last_l - 1 - i) * dst_sl] = s2;
	}
	// The loop above wrote limbs last_l - 1 - min_i down to last_l - nb_limbs_to_write: zero everything below
	int min_i_2 = min_i > nb_limbs_to_write ? min_i : nb_limbs_to_write;
	for (int i = last_l - 1 - min_i_2; i >= 0; --i)
	{
		dst[i * dst_sl] = 0;
	}
}

/**
 * Converts a vector of signs and another of magnitudes of tnx values into a bivariate polynomial/vector while
 * putting the LSB of the stnx value in the position of exponent 2^-lsb_pos
 *
 * This function (as opposed to the non-vec variant), expects the output vector to have been
 * zeroed before being called for performance reasons.
 *
 * @param mag_vec     A contiguous vector of the magnitudes of the input values
 * @param sgn_vec     A contiguous vector of the signs of the input values
 * @param lsb_pos     Position where the LSB of the inputs should be placed. One should use 63 if no shift is to be performed,
 * 			      but both positive and negative values can be used to multiply/divide by powers of 2 while decomposing
 * @param dst 	  The destination bivariate polynomial, which should be given with all coefficients set to 0
 * @param dst_sl      The stride between occurrences of different limbs of the same coefficient in the output.
 * @param nn Number of coefficients
 * @param kappa Bits per limb
 * @param l_a Number of limbs of dst
 */
static inline void biv_decomp_internal_vec(uint64_t* mag_vec, uint8_t* sgn_vec, int lsb_pos, int64_t* dst,
                                           int64_t dst_sl, uint64_t nn, int kappa, int l_a)
{
	assert(kappa <= 63);

	int last_l   = pvdai_i32_div_round_up(lsb_pos, kappa);  // limb number where lsb_pos falls
	int k_offset = last_l * kappa - lsb_pos;  // position (bit) in the last written limb where lsb_pos falls
	// Equivalently, number of bits in the last limb that are to the right of it and thus will be 0
	assert(k_offset >= 0 && k_offset < kappa);

	uint64_t mask = 0;

	// Compute the offset-carry mask that converts [0, 2^K) into [-2^(K-1), 2^(K-1))
	// With 1-bit limbs, the digits are the bits of the magnitude: balanced digits -1 and 0 have no positive value.
	// sgn_ext reads the bit 1 as -1, which the opposite sign corrects.
	const int flip = kappa == 1;
	for (uint64_t i = 1; kappa > 1 && (i * kappa - 1 - k_offset) < 64; ++i)
	{
		mask += 1ULL << (i * kappa - 1 - k_offset);
	}

	// Add the mask and xor by it to do the conversion from [0, 2^K) to [-2^(K-1), 2^(K-1))
	// if we interpret each K bit group as a 2-complement K-long value
	//
	// Later, the sgn_ext function will be used to retrieve each K-bit group into its own
	// bivariate coefficient, negating it if its sign is negative
	for (uint64_t p = 0; p < nn; ++p)
	{
		mag_vec[p] += mask;
		mag_vec[p] ^= mask;
	}

	// We should start at either limb last_l (last_l-1 position)
	// or l_a if l_a is smaller
	int min_i = last_l - l_a < 0 ? 0 : last_l - l_a;  // min_i = max (last_l - l_a, 0)

	// The number of (potentially) non-zero limbs we have to write to is the minimum between:
	int max_limbs_due_depth = last_l;  // The number of limbs from most significant to the one containing lsb_pos
	int max_limbs_due_to_input_bits = pvdai_i32_div_round_up(
	    64 + k_offset, kappa);  // Number of limbs that the magnitude can have non-zero values for,
	// due to using (at most) 63 bits for the magnitude, one for the carry of the balanced digits, and the least
	// significant limb having its k_offset LSBs set to 0
	int nb_limbs_to_write =
	    max_limbs_due_depth < max_limbs_due_to_input_bits ? max_limbs_due_depth : max_limbs_due_to_input_bits;

	for (int i = min_i; i < nb_limbs_to_write; ++i)
	{
		if (i == 0)
			for (uint64_t p = 0; p < nn; ++p)
			{
				// For the least significant limb, take into account the rightmost bits that need to be set to 0 due to
				// lsb_pos/k_offset
				uint64_t stnxt_tmp                 = mag_vec[p] << k_offset;
				uint64_t s                         = select_bits(stnxt_tmp, 0, kappa);
				int64_t s2                         = sgn_ext(s, kappa - 1, sgn_vec[p] ^ flip);
				dst[(last_l - 1 - i) * dst_sl + p] = s2;
			}
		else
			for (uint64_t p = 0; p < nn; ++p)
			{
				// Select the corresponding K bit group
				uint64_t s = select_bits(mag_vec[p], i * kappa - k_offset, kappa);
				// Extend the K-bit 2-complement value (that the mask generated) into 64 bits,
				// and invert the sign if the input sign was negative
				// This step is what makes the output be in [-2^(K-1), 2^(K-1)] instead of [-2^(K-1), 2^(K-1))
				int64_t s2                         = sgn_ext(s, kappa - 1, sgn_vec[p] ^ flip);
				dst[(last_l - 1 - i) * dst_sl + p] = s2;
			}
	}
}

int pvda_tnx_to_biv(const PvdaBackend* be, const PvdaBivView* res, const PvdaTnx* a, int64_t bit_offset)
{
	PvdaStatus status = PVDA_STATUS_OK;
	uint64_t* mag_vec = NULL;
	uint8_t* sgn_vec  = NULL;
	int64_t* buf      = NULL;
	PVDA_TRY(check_univ(res, a->nn));
	PVDA_TRY(check_bit_offset(bit_offset));
	uint64_t nn = a->nn;

	mag_vec = malloc(sizeof(uint64_t) * nn);
	sgn_vec = malloc(sizeof(uint8_t) * nn);
	buf     = new_host_buffer(res);
	PVDA_TRY_ALLOC(mag_vec);
	PVDA_TRY_ALLOC(sgn_vec);
	PVDA_TRY_ALLOC(buf);

	// Decompose the tnx values into sign and magnitude
	for (uint64_t p = 0; p < nn; ++p)
	{
		uint64_t tnx_val = a->ptr[p];
		// The mask is all 1s for negative numbers, all 0 for positive
		uint64_t mask = (uint64_t)(((int64_t)tnx_val) >> 63);
		// Branchless absolute value using the mask
		uint64_t abs_val = (tnx_val ^ mask) - mask;
		// magnitude (divided by 2 to ensure no carry overflow)
		mag_vec[p] = (abs_val >> 1);
		sgn_vec[p] = mask & 1;
	}
	// lsb_pos is 63 + bit_offset due to mag_vec being a tnx to which we have removed its LSB
	// and shifted right by 1, thus its implicit denominator is 2^-63
	biv_decomp_internal_vec(mag_vec, sgn_vec, (int)(63 + bit_offset), buf, (int64_t)nn, nn, (int)res->log2_base,
	                        (int)res->nb_limbs);
	PVDA_TRY(pvdai_biv_load(be, res, buf));

cleanup:
	// a can hold noise or a decryption
	if (mag_vec) pvdai_mem_zero_secure(mag_vec, sizeof(uint64_t) * a->nn);
	if (sgn_vec) pvdai_mem_zero_secure(sgn_vec, sizeof(uint8_t) * a->nn);
	free(mag_vec);
	free(sgn_vec);
	free_host_buffer(buf, res);
	return status;
}

int pvda_znx_to_biv(const PvdaBackend* be, const PvdaBivView* res, const PvdaZnx* a, int64_t bit_offset)
{
	PvdaStatus status = PVDA_STATUS_OK;
	uint64_t* mag_vec = NULL;
	uint8_t* sgn_vec  = NULL;
	int64_t* buf      = NULL;
	PVDA_TRY(check_univ(res, a->nn));
	PVDA_TRY(check_bit_offset(bit_offset));
	uint64_t nn = a->nn;

	mag_vec = malloc(sizeof(uint64_t) * nn);
	sgn_vec = malloc(sizeof(uint8_t) * nn);
	buf     = new_host_buffer(res);
	PVDA_TRY_ALLOC(mag_vec);
	PVDA_TRY_ALLOC(sgn_vec);
	PVDA_TRY_ALLOC(buf);

	// Decompose the znx values into sign and magnitude
	for (uint64_t p = 0; p < nn; ++p)
	{
		uint64_t znx_val = (uint64_t)a->ptr[p];
		uint64_t mask    = (uint64_t)(((int64_t)znx_val) >> 63);
		uint64_t abs_val = (znx_val ^ mask) - mask;
		// magnitude, not divided since the input is in znx and not tnx
		mag_vec[p] = abs_val;
		sgn_vec[p] = mask & 1;
	}
	if (bit_offset > 0)
		biv_decomp_internal_vec(mag_vec, sgn_vec, (int)bit_offset, buf, (int64_t)nn, nn, (int)res->log2_base,
		                        (int)res->nb_limbs);
	PVDA_TRY(pvdai_biv_load(be, res, buf));

cleanup:
	// The key generations convert polynomials derived from the secret key
	if (mag_vec) pvdai_mem_zero_secure(mag_vec, sizeof(uint64_t) * a->nn);
	if (sgn_vec) pvdai_mem_zero_secure(sgn_vec, sizeof(uint8_t) * a->nn);
	free(mag_vec);
	free(sgn_vec);
	free_host_buffer(buf, res);
	return status;
}

// IEEE 754 double precision mask for sign (bit 63) and mantissa (bits[51:0])
#define DOUBLE_SGN_AND_MANTISSA_BMASK ((1ULL << 63) + (1ULL << 52) - 1)

int pvda_rnx_to_biv(const PvdaBackend* be, const PvdaBivView* res, const PvdaRnx* a, int64_t bit_offset)
{
	PvdaStatus status = PVDA_STATUS_OK;
	int64_t* buf      = NULL;
	PVDA_TRY(check_univ(res, a->nn));
	PVDA_TRY(check_bit_offset(bit_offset));
	uint64_t nn = a->nn;
	buf         = new_host_buffer(res);
	PVDA_TRY_ALLOC(buf);

	for (uint64_t p = 0; p < nn; ++p)
	{
		double val = a->ptr[p];
		uint64_t s_val;
		// Reads the IEEE 754 layout of the double
		memcpy(&s_val, &val, sizeof(double));

		// IEEE 754 exponent (select bits and undo 1023 fixed offset)
		int exp = (int)select_bits(s_val, 52, 11);
		if (exp == 2047) PVDA_FAIL(PVDA_STATUS_INVALID_ARGUMENT, "pvda_rnx_to_biv: coefficient is not finite");
		exp -= 1023;

		// The least significant bit has weight 2^-lsb_pos: with lsb_pos <= 0 the value is 0 mod 1
		int64_t lsb_pos = 52 - exp + bit_offset;
		if (lsb_pos <= 0) continue;
		// Every bit of the significand lies below the last limb
		if (lsb_pos > (int64_t)(res->log2_base * res->nb_limbs) + 64) continue;

		// IEEE 754 significand
		s_val &= DOUBLE_SGN_AND_MANTISSA_BMASK;

		// Add implicit bit. In the case of denormal numbers, this makes the computation wrong by
		// the minimum non-denormal distance, which is a somewhat graceful failing
		s_val |= (1ULL << 52);
		biv_decomp_internal(s_val, (int)lsb_pos, buf + p, (int64_t)nn, (int)res->log2_base, (int)res->nb_limbs);
	}
	PVDA_TRY(pvdai_biv_load(be, res, buf));

cleanup:
	free_host_buffer(buf, res);
	return status;
}

// =============================================
// |                                           |
// |        Multi-precision helpers            |
// |                                           |
// =============================================

// A multi-precision value is nw 64-bit words, little-endian word order, two's complement.

/** @brief floor(pos / 64) for any sign of pos */
static inline int64_t mp_floor_div64(int64_t pos) { return pos >= 0 ? pos / 64 : -((-pos + 63) / 64); }

/** @brief Word w of x, sign-extended above the top word and 0 below word 0. */
static inline uint64_t mp_word_at(const uint64_t* x, uint64_t nw, int64_t w)
{
	if (w < 0) return 0;
	if ((uint64_t)w >= nw) return ((int64_t)x[nw - 1] < 0) ? UINT64_MAX : 0;
	return x[w];
}

/** @brief The 64 bits of x starting at bit pos (bit i of the result is bit pos + i of x). pos can be negative. */
static inline uint64_t mp_window(const uint64_t* x, uint64_t nw, int64_t pos)
{
	int64_t w  = mp_floor_div64(pos);
	int64_t sh = pos - 64 * w;  // in [0, 64)
	uint64_t r = mp_word_at(x, nw, w) >> sh;
	if (sh) r |= mp_word_at(x, nw, w + 1) << (64 - sh);
	return r;
}

/** @brief acc += v * 2^pos mod 2^(64 * nw), for pos >= 0. */
static inline void mp_add_shifted_i64(uint64_t* acc, uint64_t nw, int64_t v, uint64_t pos)
{
	uint64_t w = pos / 64;
	if (w >= nw) return;
	uint64_t sh  = pos % 64;
	uint64_t ext = v < 0 ? UINT64_MAX : 0;

	// v * 2^sh as two words (lo, hi), then sign extension
	uint64_t lo = (uint64_t)v << sh;
	uint64_t hi = sh ? (uint64_t)(v >> (64 - sh)) : ext;

	uint64_t carry = 0;
	for (uint64_t i = w; i < nw; ++i)
	{
		uint64_t add = i == w ? lo : (i == w + 1 ? hi : ext);
		uint64_t s   = acc[i] + add;
		uint64_t c1  = s < add;
		uint64_t s2  = s + carry;
		uint64_t c2  = s2 < carry;
		acc[i]       = s2;
		carry        = c1 | c2;
	}
}

// =============================================
// |                                           |
// |           Univ MP <-> Biv                 |
// |                                           |
// =============================================

int pvda_znx_mp_to_biv(const PvdaBackend* be, const PvdaBivView* res, const PvdaZnxMp* a, int64_t bit_offset)
{
	PvdaStatus status = PVDA_STATUS_OK;
	int64_t* buf      = NULL;
	PVDA_TRY(check_univ(res, a->nn));
	PVDA_TRY(check_bit_offset(bit_offset));
	if (a->nb_words == 0) PVDA_FAIL(PVDA_STATUS_INVALID_ARGUMENT, "pvda_znx_mp_to_biv: no words");
	buf = new_host_buffer(res);
	PVDA_TRY_ALLOC(buf);

	const int64_t kappa  = (int64_t)res->log2_base;
	const int64_t l      = (int64_t)res->nb_limbs;
	const int64_t stride = (int64_t)res->nn;
	const uint64_t mask  = (1ULL << kappa) - 1;
	const uint64_t half  = 1ULL << (kappa - 1);
	const uint64_t nw    = a->nb_words;

	// Limb i holds the bits of a at positions [bit_offset - K(i+1), bit_offset - Ki), balanced into
	// [-2^(K-1), 2^(K-1)) from the least significant limb up, carrying into the next limb.
	int64_t lsb_pos = bit_offset - kappa * l;

	for (uint64_t p = 0; p < a->nn; ++p)
	{
		const uint64_t* x = a->ptr + p * nw;

		// Round to nearest: carry the bit right below the least significant limb
		uint64_t carry = lsb_pos > 0 ? (mp_window(x, nw, lsb_pos - 1) & 1) : 0;

		for (int64_t i = l - 1; i >= 0; --i)
		{
			uint64_t digit = (mp_window(x, nw, bit_offset - kappa * (i + 1)) & mask) + carry;
			if (digit >= half)
			{
				buf[i * stride + (int64_t)p] = (int64_t)(digit - (1ULL << kappa));
				carry                        = 1;
			}
			else
			{
				buf[i * stride + (int64_t)p] = (int64_t)digit;
				carry                        = 0;
			}
		}
	}
	PVDA_TRY(pvdai_biv_load(be, res, buf));

cleanup:
	free_host_buffer(buf, res);
	return status;
}

// =============================================
// |                                           |
// |                Biv -> Univ                |
// |                                           |
// =============================================

int pvda_biv_to_znx_mp(const PvdaBackend* be, PvdaZnxMp* res, const PvdaBivView* a, int64_t bit_offset)
{
	PvdaStatus status = PVDA_STATUS_OK;
	uint64_t* acc     = NULL;
	int64_t* buf      = NULL;
	uint64_t acc_nw   = 0;
	PVDA_TRY(check_univ(a, res->nn));
	PVDA_TRY(check_bit_offset(bit_offset));
	if (res->nb_words == 0) PVDA_FAIL(PVDA_STATUS_INVALID_ARGUMENT, "pvda_biv_to_znx_mp: no words");
	buf = new_host_buffer(a);
	PVDA_TRY_ALLOC(buf);
	PVDA_TRY(pvdai_biv_store(be, buf, a));

	const int64_t kappa  = (int64_t)a->log2_base;
	const int64_t l      = (int64_t)a->nb_limbs;
	const int64_t stride = (int64_t)a->nn;
	const uint64_t nw    = res->nb_words;

	// Limb i has weight 2^(bit_offset - K(i+1)). To round once at the end, the sum is accumulated with
	// frac_bits extra fractional bits so that every limb lands at a non-negative bit position.
	int64_t frac_bits = kappa * l - bit_offset;
	if (frac_bits < 0) frac_bits = 0;
	// The accumulator must hold the 64 * nw result bits above the fractional ones.
	acc_nw = nw + (uint64_t)(frac_bits + 63) / 64;

	acc = malloc(acc_nw * sizeof(uint64_t));
	PVDA_TRY_ALLOC(acc);

	for (uint64_t p = 0; p < a->nn; ++p)
	{
		memset(acc, 0, acc_nw * sizeof(uint64_t));

		for (int64_t i = 0; i < l; ++i)
		{
			int64_t pos = bit_offset - kappa * (i + 1) + frac_bits;  // >= 0 by choice of frac_bits
			mp_add_shifted_i64(acc, acc_nw, buf[i * stride + (int64_t)p], (uint64_t)pos);
		}

		// Round to nearest (ties up) by adding one half before dropping the fractional bits
		if (frac_bits > 0) mp_add_shifted_i64(acc, acc_nw, 1, (uint64_t)(frac_bits - 1));

		uint64_t* coef = res->ptr + p * nw;
		for (uint64_t w = 0; w < nw; ++w) coef[w] = mp_window(acc, acc_nw, (int64_t)(64 * w) + frac_bits);
	}

cleanup:
	if (acc) pvdai_mem_zero_secure(acc, acc_nw * sizeof(uint64_t));
	free(acc);
	free_host_buffer(buf, a);
	return status;
}

int pvda_biv_to_rnx(const PvdaBackend* be, PvdaRnx* res, const PvdaBivView* a, int64_t bit_offset)
{
	PvdaStatus status = PVDA_STATUS_OK;
	int64_t* buf      = NULL;
	PVDA_TRY(check_univ(a, res->nn));
	PVDA_TRY(check_bit_offset(bit_offset));
	buf = new_host_buffer(a);
	PVDA_TRY_ALLOC(buf);
	PVDA_TRY(pvdai_biv_store(be, buf, a));

	uint64_t nn = a->nn;
	// res(X^p) = Sum_i{1,l}[a(X^p, Y^i) * 2^(-kappa*i)]
	double pkappa = exp2(-(double)a->log2_base);
	for (uint64_t p = 0; p < nn; p++)
	{
		double acc = 0;
		for (uint64_t i = a->nb_limbs; i >= 1; --i)
		{
			acc += (double)buf[(i - 1) * nn + p];
			acc *= pkappa;
		}
		res->ptr[p] = bit_offset != 0 ? ldexp(acc, (int)bit_offset) : acc;
	}

cleanup:
	free_host_buffer(buf, a);
	return status;
}

int pvda_biv_to_tnx(const PvdaBackend* be, PvdaTnx* res, const PvdaBivView* a, int64_t bit_offset)
{
	PvdaStatus status = PVDA_STATUS_OK;
	int64_t* buf      = NULL;
	PVDA_TRY(check_univ(a, res->nn));
	PVDA_TRY(check_bit_offset(bit_offset));
	buf = new_host_buffer(a);
	PVDA_TRY_ALLOC(buf);
	PVDA_TRY(pvdai_biv_store(be, buf, a));

	uint64_t nn    = a->nn;
	uint64_t kappa = a->log2_base;
	memset(res->ptr, 0, nn * sizeof(uint64_t));
	for (uint64_t i = 0; i < a->nb_limbs; ++i)
	{
		int64_t shft_amt = 64 + bit_offset - (int64_t)kappa - (int64_t)(i * kappa);
		if (shft_amt >= 64 || shft_amt <= -64) continue;
		for (uint64_t p = 0; p < nn; p++)
		{
			// A shift by a negative amount is undefined in C: shift the magnitude the other way, towards 0
			int64_t c        = buf[i * nn + p];
			uint64_t mag     = c < 0 ? 0 - (uint64_t)c : (uint64_t)c;
			uint64_t shifted = shft_amt >= 0 ? mag << shft_amt : mag >> -shft_amt;
			res->ptr[p] += c < 0 ? 0 - shifted : shifted;
		}
	}

cleanup:
	free_host_buffer(buf, a);
	return status;
}

// =============================================
// |                                           |
// |          DFT and prepared domains         |
// |                                           |
// =============================================

PvdaBivDft* pvda_biv_dft_new(const PvdaBackend* be, uint64_t size) { return pvdai_biv_dft_new(be, size); }

void pvda_biv_dft_free(const PvdaBackend* be, PvdaBivDft* a) { pvdai_biv_dft_free(be, a); }

int pvda_biv_coef_to_dft(const PvdaBackend* be, PvdaBivDft* res, const PvdaBivView* a, uint64_t res_size)
{
	return pvdai_biv_coef_to_dft(be, res, a, res_size);
}

int pvda_biv_dft_to_coef(const PvdaBackend* be, const PvdaBivView* res, const PvdaBivDft* a, uint64_t a_size)
{
	return pvdai_biv_dft_to_coef(be, res, a, a_size, NULL);
}

PvdaBivPrep* pvda_biv_prep_new(const PvdaBackend* be, uint64_t size) { return pvdai_biv_prep_new(be, size); }

void pvda_biv_prep_free(const PvdaBackend* be, PvdaBivPrep* a) { pvdai_biv_prep_free(be, a); }

int pvda_biv_coef_to_prep(const PvdaBackend* be, PvdaBivPrep* res, const PvdaBivView* a, uint64_t res_size)
{
	return pvdai_biv_coef_to_prep(be, res, a, res_size, NULL);
}
