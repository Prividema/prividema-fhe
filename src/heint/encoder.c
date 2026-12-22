#include "pvda/heint/encoder.h"

#include <math.h>
#include <stdlib.h>

#include "common/compat_internal.h"
#include "common/error_internal.h"
#include "common/log_internal.h"
#include "common/math_internal.h"
#include "heint/encoder_private.h"
#include "heint/montgomery_private.h"
#include "pvda/common/status.h"
#include "pvda/poly/biv.h"
#include "pvda/poly/univ.h"

struct pvda_heint_encoder
{
	uint64_t nn;       ///< Ring dimension
	uint64_t t;        ///< Plaintext modulus
	uint64_t t_tilde;  ///< -t^-1 mod 2^32
	uint64_t r2;       ///< 2^64 mod t
	uint64_t nn_inv;   ///< N^-1 mod t, in Montgomery form
	uint64_t* roots;   ///< The 2N powers of a primitive 2N-th root of unity, in Montgomery form
	uint64_t* group;   ///< 5^j mod 2N, for j < N/2
};

// =============================================
// |                                           |
// |              Encoder                      |
// |                                           |
// =============================================

/** @brief base^exp mod m, for m < 2^32. */
static uint64_t pow_mod(uint64_t base, uint64_t exp, uint64_t m)
{
	uint64_t ans  = 1 % m;
	uint64_t mult = base % m;
	while (exp > 0)
	{
		if (exp & 1) ans = (ans * mult) % m;
		exp  = exp / 2;
		mult = (mult * mult) % m;
	}
	return ans;
}

uint64_t pvdai_ntt_get_root(uint64_t nn, uint64_t t)
{
	if (nn == 0 || t < 3 || (t - 1) % (2 * nn) != 0) return 0;
	for (uint64_t c = 2; c < t; ++c)
	{
		uint64_t g = pow_mod(c, (t - 1) / (2 * nn), t);
		if (pow_mod(g, nn, t) == t - 1) return g;
	}
	return 0;
}

static int is_prime(uint64_t t)
{
	if (t < 4) return t >= 2;
	if (t % 2 == 0) return 0;
	for (uint64_t d = 3; d * d <= t; d += 2)
		if (t % d == 0) return 0;
	return 1;
}

PvdaHeintEncoder* pvda_heint_encoder_new(uint64_t nn, uint64_t t)
{
	if (nn < 2 || (nn & (nn - 1)) != 0)
	{
		pvdai_log_print_error(PVDA_STATUS_INVALID_ARGUMENT, "pvda_heint_encoder_new: nn is not a power of two >= 2");
		return NULL;
	}
	if (t > (UINT64_C(1) << 31) || nn > t / 2 || (t - 1) % (2 * nn) != 0 || !is_prime(t))
	{
		pvdai_log_print_error(PVDA_STATUS_INVALID_ARGUMENT,
		                      "pvda_heint_encoder_new: t is not a prime <= 2^31 with t = 1 mod 2N");
		return NULL;
	}

	PvdaHeintEncoder* a = malloc(sizeof(PvdaHeintEncoder));
	if (!a) return NULL;
	*a = (PvdaHeintEncoder){.nn      = nn,
	                        .t       = t,
	                        .t_tilde = pvdai_montgomery_get_tilde(t),
	                        .r2      = pvdai_montgomery_get_r2(t),
	                        .roots   = malloc(2 * nn * sizeof(uint64_t)),
	                        .group   = malloc(nn / 2 * sizeof(uint64_t))};
	if (!a->roots || !a->group)
	{
		pvda_heint_encoder_free(a);
		return NULL;
	}
	a->nn_inv = pvdai_montgomery_encode(pvdai_i64_invert_mod((int64_t)nn, (int64_t)t), t, a->t_tilde, a->r2);

	uint64_t root = pvdai_ntt_get_root(nn, t);
	uint64_t v    = 1;
	for (uint64_t i = 0; i < 2 * nn; ++i)
	{
		a->roots[i] = pvdai_montgomery_encode(v, t, a->t_tilde, a->r2);
		v           = (v * root) % t;
	}
	uint64_t g = 1;
	for (uint64_t j = 0; j < nn / 2; ++j)
	{
		a->group[j] = g;
		g           = (g * 5) & (2 * nn - 1);
	}
	return a;
}

void pvda_heint_encoder_free(PvdaHeintEncoder* a)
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

/** @brief A copy of the nn elements of a in Montgomery form, or NULL. */
static uint64_t* new_montgomery(const PvdaHeintEncoder* encoder, const uint64_t* a)
{
	uint64_t* res = malloc(encoder->nn * sizeof(uint64_t));
	if (!res) return NULL;
	for (uint64_t i = 0; i < encoder->nn; ++i)
		res[i] = pvdai_montgomery_encode(a[i], encoder->t, encoder->t_tilde, encoder->r2);
	return res;
}

int pvdai_heint_slots_to_coef(const PvdaHeintEncoder* encoder, uint64_t* res, const uint64_t* slots)
{
	PvdaStatus status = PVDA_STATUS_OK;
	const uint64_t nn = encoder->nn, t = encoder->t, t_tilde = encoder->t_tilde, mask = 2 * nn - 1;
	uint64_t* in = new_montgomery(encoder, slots);
	PVDA_TRY_ALLOC(in);

	for (uint64_t i = 0; i < nn; ++i)
	{
		// The products are in [0, t): N of them can exceed 2^32 but not 2^64, so they are reduced once at the end
		uint64_t sum = 0;
		for (uint64_t j = 0; j < nn / 2; ++j)
		{
			uint64_t e = encoder->group[j] * i;
			sum += pvdai_montgomery_mul(in[j], encoder->roots[(0 - e) & mask], t, t_tilde);
			sum += pvdai_montgomery_mul(in[j + nn / 2], encoder->roots[e & mask], t, t_tilde);
		}
		sum    = pvdai_montgomery_mul(sum % t, encoder->nn_inv, t, t_tilde);
		res[i] = pvdai_montgomery_decode(sum, t, t_tilde);
	}
cleanup:
	free(in);
	return status;
}

int pvdai_heint_coef_to_slots(const PvdaHeintEncoder* encoder, uint64_t* slots, const uint64_t* a)
{
	PvdaStatus status = PVDA_STATUS_OK;
	const uint64_t nn = encoder->nn, t = encoder->t, t_tilde = encoder->t_tilde, mask = 2 * nn - 1;
	uint64_t* in = new_montgomery(encoder, a);
	PVDA_TRY_ALLOC(in);

	for (uint64_t j = 0; j < nn / 2; ++j)
	{
		// The sums stay below N * t <= t * 2^32, which pvdai_montgomery_decode accepts
		uint64_t sum_1 = 0;
		uint64_t sum_2 = 0;
		for (uint64_t i = 0; i < nn; ++i)
		{
			uint64_t e = encoder->group[j] * i;
			sum_1 += pvdai_montgomery_mul(in[i], encoder->roots[e & mask], t, t_tilde);
			sum_2 += pvdai_montgomery_mul(in[i], encoder->roots[(0 - e) & mask], t, t_tilde);
		}
		slots[j]          = pvdai_montgomery_decode(sum_1, t, t_tilde);
		slots[j + nn / 2] = pvdai_montgomery_decode(sum_2, t, t_tilde);
	}
cleanup:
	free(in);
	return status;
}

// =============================================
// |                                           |
// |              Encoding                     |
// |                                           |
// =============================================

int pvda_heint_encode(const PvdaBackend* be, const PvdaBivView* res, const PvdaHeintEncoder* encoder,
                      const uint64_t* slots)
{
	PvdaStatus status = PVDA_STATUS_OK;
	uint64_t* coefs   = NULL;
	PvdaRnx* rnx      = NULL;
	PvdaTnx* tnx      = NULL;
	if (encoder->nn != pvda_backend_get_nn(be))
		PVDA_FAIL(PVDA_STATUS_SIZE_MISMATCH, "pvda_heint_encode: encoder and backend ring dimensions differ");
	if (res->nb_limbs < 64 && res->nb_limbs * res->log2_base < 64 &&
	    (UINT64_C(1) << (res->nb_limbs * res->log2_base)) <= 2 * encoder->t)
		PVDA_FAIL(PVDA_STATUS_INVALID_ARGUMENT, "pvda_heint_encode: res has too few limbs to hold multiples of 1/t");
	coefs = malloc(encoder->nn * sizeof(uint64_t));
	rnx   = pvda_rnx_new(encoder->nn);
	tnx   = pvda_tnx_new(encoder->nn);
	PVDA_TRY_ALLOC(coefs);
	PVDA_TRY_ALLOC(rnx);
	PVDA_TRY_ALLOC(tnx);

	PVDA_TRY(pvdai_heint_slots_to_coef(encoder, coefs, slots));
	const double scale = 1.0 / (double)encoder->t;
	for (uint64_t i = 0; i < encoder->nn; ++i) rnx->ptr[i] = scale * (double)coefs[i];
	PVDA_TRY(pvda_rnx_to_tnx(tnx, rnx));
	PVDA_TRY(pvda_tnx_to_biv(be, res, tnx, 0));
cleanup:
	free(coefs);
	pvda_rnx_free(rnx);
	pvda_tnx_free(tnx);
	return status;
}

int pvda_heint_decode(const PvdaBackend* be, uint64_t* slots, const PvdaHeintEncoder* encoder, const PvdaBivView* a)
{
	PvdaStatus status = PVDA_STATUS_OK;
	uint64_t* coefs   = NULL;
	PvdaRnx* rnx      = NULL;
	if (encoder->nn != pvda_backend_get_nn(be))
		PVDA_FAIL(PVDA_STATUS_SIZE_MISMATCH, "pvda_heint_decode: encoder and backend ring dimensions differ");
	coefs = malloc(encoder->nn * sizeof(uint64_t));
	rnx   = pvda_rnx_new(encoder->nn);
	PVDA_TRY_ALLOC(coefs);
	PVDA_TRY_ALLOC(rnx);

	PVDA_TRY(pvda_biv_to_rnx(be, rnx, a, 0));
	for (uint64_t i = 0; i < encoder->nn; ++i)
	{
		// Representative in [0, 1], then in [0, t]. The transform reduces t to 0
		double x = rnx->ptr[i] - floor(rnx->ptr[i]);
		coefs[i] = (uint64_t)llround((double)encoder->t * x);
	}
	PVDA_TRY(pvdai_heint_coef_to_slots(encoder, slots, coefs));
cleanup:
	free(coefs);
	// a can be a decryption, whose noise depends on the secret key
	if (rnx) pvdai_mem_zero_secure(rnx->ptr, rnx->nn * sizeof(double));
	pvda_rnx_free(rnx);
	return status;
}
