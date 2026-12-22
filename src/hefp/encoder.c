#include "pvda/hefp/encoder.h"

#include <stdlib.h>
#include <string.h>

#include "common/compat_internal.h"
#include "common/complex_internal.h"
#include "common/error_internal.h"
#include "common/log_internal.h"
#include "common/math_internal.h"
#include "hefp/encoder_private.h"
#include "pvda/common/status.h"
#include "pvda/poly/biv.h"
#include "pvda/poly/univ.h"

struct pvda_hefp_encoder
{
	uint64_t nn;         ///< Ring dimension
	PvdaComplex* roots;  ///< The 2N powers of exp(i * pi / N)
	uint64_t* group;     ///< 5^j mod 2N, for j < N/2
};

// =============================================
// |                                           |
// |              Encoder                      |
// |                                           |
// =============================================

PvdaHefpEncoder* pvda_hefp_encoder_new(uint64_t nn)
{
	if (nn < 2 || (nn & (nn - 1)) != 0)
	{
		pvdai_log_print_error(PVDA_STATUS_INVALID_ARGUMENT, "pvda_hefp_encoder_new: nn is not a power of two >= 2");
		return NULL;
	}
	if (nn > SIZE_MAX / (2 * sizeof(PvdaComplex))) return NULL;
	PvdaHefpEncoder* a = malloc(sizeof(PvdaHefpEncoder));
	if (!a) return NULL;
	*a = (PvdaHefpEncoder){
	    .nn = nn, .roots = malloc(2 * nn * sizeof(PvdaComplex)), .group = malloc(nn / 2 * sizeof(uint64_t))};
	if (!a->roots || !a->group)
	{
		pvda_hefp_encoder_free(a);
		return NULL;
	}

	PvdaComplex r = pvdai_complex_get_unit(PVDA_PI / (double)nn);
	PvdaComplex v = {1, 0};
	for (uint64_t i = 0; i < 2 * nn; ++i)
	{
		a->roots[i] = v;
		v           = pvdai_complex_mul(v, r);
	}
	uint64_t g = 1;
	for (uint64_t j = 0; j < nn / 2; ++j)
	{
		a->group[j] = g;
		g           = (g * 5) & (2 * nn - 1);
	}
	return a;
}

void pvda_hefp_encoder_free(PvdaHefpEncoder* a)
{
	if (!a) return;
	free(a->roots);
	free(a->group);
	free(a);
}

// =============================================
// |                                           |
// |              Transforms                   |
// |                                           |
// =============================================

/** @brief Permutes the n elements of a (n a power of two) in bit-reversed order. */
static void bit_reverse(PvdaComplex* a, uint64_t n)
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
			PvdaComplex tmp = a[i];
			a[i]            = a[j];
			a[j]            = tmp;
		}
	}
}

/** @brief Slots to packed coefficients (re: coefficient i, im: coefficient i + n), after Lattigo's SpecialFFTDouble. */
static void transform_inverse(const PvdaHefpEncoder* encoder, PvdaComplex* a, uint64_t n)
{
	for (uint64_t len = n; len > 1; len /= 2)
	{
		uint64_t half = len / 2;
		uint64_t gap  = encoder->nn / (2 * len);  // 4 * len roots out of 2N
		for (uint64_t i = 0; i < n; i += len)
		{
			for (uint64_t j = 0; j < half; ++j)
			{
				PvdaComplex root = encoder->roots[(4 * len - (encoder->group[j] & (4 * len - 1))) * gap];
				PvdaComplex u    = a[i + j];
				PvdaComplex v    = a[i + j + half];
				a[i + j]         = pvdai_complex_add(u, v);
				a[i + j + half]  = pvdai_complex_mul(pvdai_complex_sub(u, v), root);
			}
		}
	}
	for (uint64_t i = 0; i < n; ++i) a[i] = pvdai_complex_div_scalar(a[i], (double)n);
	bit_reverse(a, n);
}

/** @brief Inverse of transform_inverse. */
static void transform(const PvdaHefpEncoder* encoder, PvdaComplex* a, uint64_t n)
{
	bit_reverse(a, n);
	for (uint64_t len = 2; len <= n; len *= 2)
	{
		uint64_t half = len / 2;
		uint64_t gap  = encoder->nn / (2 * len);  // 4 * len roots out of 2N
		for (uint64_t i = 0; i < n; i += len)
		{
			for (uint64_t j = 0; j < half; ++j)
			{
				PvdaComplex root = encoder->roots[(encoder->group[j] & (4 * len - 1)) * gap];
				PvdaComplex u    = a[i + j];
				PvdaComplex v    = pvdai_complex_mul(a[i + j + half], root);
				a[i + j]         = pvdai_complex_add(u, v);
				a[i + j + half]  = pvdai_complex_sub(u, v);
			}
		}
	}
}

/** @brief The bit offset of the conversions between univariates and bivariates, for a scale of 2^log2_scale. */
static int64_t bit_offset(int64_t log2_scale) { return log2_scale == INT64_MIN ? INT64_MAX : -log2_scale; }

/** @brief 0 if nb_slots is a power of two <= N/2 and nn is the ring dimension of the encoder. */
static int check_sizes(const PvdaHefpEncoder* encoder, uint64_t nn, uint64_t nb_slots)
{
	if (encoder->nn != nn)
		return pvdai_log_print_error(PVDA_STATUS_SIZE_MISMATCH, "hefp: the ring dimension of the encoder differs");
	if (nb_slots == 0 || (nb_slots & (nb_slots - 1)) != 0 || nb_slots > nn / 2)
		return pvdai_log_print_error(PVDA_STATUS_INVALID_ARGUMENT,
		                             "hefp: the number of slots is not a power of two <= N/2");
	return PVDA_STATUS_OK;
}

int pvdai_hefp_slots_to_rnx(const PvdaHefpEncoder* encoder, PvdaRnx* res, const PvdaComplex* slots, uint64_t nb_slots)
{
	PvdaStatus status = PVDA_STATUS_OK;
	PvdaComplex* tmp  = NULL;
	PVDA_TRY(check_sizes(encoder, res->nn, nb_slots));
	tmp = malloc(nb_slots * sizeof(PvdaComplex));
	PVDA_TRY_ALLOC(tmp);

	memcpy(tmp, slots, nb_slots * sizeof(PvdaComplex));
	transform_inverse(encoder, tmp, nb_slots);
	const uint64_t half = res->nn / 2;
	const uint64_t gap  = half / nb_slots;
	for (uint64_t i = 0; i < res->nn; ++i) res->ptr[i] = 0;
	for (uint64_t i = 0; i < nb_slots; ++i)
	{
		res->ptr[i * gap]        = tmp[i].re;
		res->ptr[i * gap + half] = tmp[i].im;
	}
cleanup:
	free(tmp);
	return status;
}

int pvdai_hefp_rnx_to_slots(const PvdaHefpEncoder* encoder, PvdaComplex* slots, const PvdaRnx* a, uint64_t nb_slots)
{
	PvdaStatus status = PVDA_STATUS_OK;
	PVDA_TRY(check_sizes(encoder, a->nn, nb_slots));
	const uint64_t half = a->nn / 2;
	const uint64_t gap  = half / nb_slots;
	for (uint64_t i = 0; i < nb_slots; ++i) slots[i] = (PvdaComplex){a->ptr[i * gap], a->ptr[i * gap + half]};
	transform(encoder, slots, nb_slots);
cleanup:
	return status;
}

// =============================================
// |                                           |
// |              Encoding                     |
// |                                           |
// =============================================

int pvda_hefp_encode(const PvdaBackend* be, const PvdaBivView* res, const PvdaHefpEncoder* encoder,
                     const PvdaComplex* slots, uint64_t nb_slots, int64_t log2_scale)
{
	PvdaStatus status = PVDA_STATUS_OK;
	PvdaRnx* tmp      = pvda_rnx_new(pvda_backend_get_nn(be));
	PVDA_TRY_ALLOC(tmp);
	PVDA_TRY(pvdai_hefp_slots_to_rnx(encoder, tmp, slots, nb_slots));
	PVDA_TRY(pvda_rnx_to_biv(be, res, tmp, bit_offset(log2_scale)));
cleanup:
	pvda_rnx_free(tmp);
	return status;
}

int pvda_hefp_decode(const PvdaBackend* be, PvdaComplex* slots, const PvdaHefpEncoder* encoder, const PvdaBivView* a,
                     uint64_t nb_slots, int64_t log2_scale)
{
	PvdaStatus status = PVDA_STATUS_OK;
	PvdaRnx* tmp      = pvda_rnx_new(pvda_backend_get_nn(be));
	PVDA_TRY_ALLOC(tmp);
	PVDA_TRY(pvda_biv_to_rnx(be, tmp, a, bit_offset(log2_scale)));
	PVDA_TRY(pvdai_hefp_rnx_to_slots(encoder, slots, tmp, nb_slots));
cleanup:
	// a can be a decryption, whose noise depends on the secret key
	if (tmp) pvdai_mem_zero_secure(tmp->ptr, tmp->nn * sizeof(double));
	pvda_rnx_free(tmp);
	return status;
}
