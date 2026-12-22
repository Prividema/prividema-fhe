#include <inttypes.h>
#include <stdint.h>
#include <string.h>

#include "adapter/backend_internal.h"
#include "pvda/common/status.h"
#include "pvda/glwe/params.h"
#include "pvda/poly/biv.h"
#include "pvda/poly/sample.h"
#include "pvda/poly/univ.h"
#include "pvda_test.h"
#include "test_utils.h"

// Tests of the multi-precision univariate polynomial type PvdaZnxMp and of its conversions.

static inline uint64_t words_for_bits(uint64_t bits) { return (bits + 63) / 64; }

/** @brief Fills every limb of pol with normalized random digits in [-2^(K-1), 2^(K-1)). */
static void random_normalized_biv(const PvdaBackend* module, const PvdaBivView* pol)
{
	PVDA_ASSERT(PVDA_EQ(int, pvda_biv_sample_uniform(module, pvda_test_rng(), pol), 0));
}

// =============================================
// |                                           |
// |           Allocation and ZnX              |
// |                                           |
// =============================================

PVDA_TEST(znx_mp, new_is_zeroed)
{
	PvdaZnxMp* pol = pvda_znx_mp_new(16, 3);
	PVDA_ASSERT((pol) != NULL);
	PVDA_ASSERT(PVDA_EQ(u64, pol->nn, 16));
	PVDA_ASSERT(PVDA_EQ(u64, pol->nb_words, 3));
	for (uint64_t i = 0; i < 16 * 3; ++i) PVDA_ASSERT(PVDA_EQ(u64, pol->ptr[i], 0));
	pvda_znx_mp_free(pol);
}

PVDA_TEST(znx_mp, new_rejects_empty)
{
	PVDA_ASSERT((pvda_znx_mp_new(0, 2)) == NULL);
	PVDA_ASSERT((pvda_znx_mp_new(8, 0)) == NULL);
	pvda_znx_mp_free(NULL);  // must not crash
}

PVDA_TEST(znx_mp, znx_round_trip_sign_extends)
{
	const uint64_t nn    = 6;
	int64_t in_coefs[6]  = {0, 1, -1, INT64_MAX, INT64_MIN, -123456789};
	int64_t out_coefs[6] = {0};
	PvdaZnx in           = {.nn = nn, .ptr = in_coefs};
	PvdaZnx out          = {.nn = nn, .ptr = out_coefs};

	PvdaZnxMp* mp = pvda_znx_mp_new(nn, 3);
	PVDA_ASSERT(PVDA_EQ(int, pvda_znx_to_znx_mp(mp, &in), 0));

	for (uint64_t p = 0; p < nn; ++p)
	{
		uint64_t ext = in.ptr[p] < 0 ? UINT64_MAX : 0;
		PVDA_ASSERT(PVDA_EQ(u64, mp->ptr[p * 3], (uint64_t)in.ptr[p]));
		PVDA_ASSERT(PVDA_EQ(u64, mp->ptr[p * 3 + 1], ext));
		PVDA_ASSERT(PVDA_EQ(u64, mp->ptr[p * 3 + 2], ext));
	}

	PVDA_ASSERT(PVDA_EQ(int, pvda_znx_mp_to_znx(&out, mp), 0));
	for (uint64_t p = 0; p < nn; ++p) PVDA_ASSERT(PVDA_EQ(i64, out.ptr[p], in.ptr[p]));

	pvda_znx_mp_free(mp);
}

PVDA_TEST(znx_mp, to_znx_detects_overflow)
{
	int64_t out_coefs[2];
	PvdaZnx out   = {.nn = 2, .ptr = out_coefs};
	PvdaZnxMp* mp = pvda_znx_mp_new(2, 2);

	// 2^64: does not fit in an int64_t, truncated to 0
	mp->ptr[0] = 0;
	mp->ptr[1] = 1;
	// 2^63 (positive, upper word 0): does not fit either
	mp->ptr[2] = 1ULL << 63;
	mp->ptr[3] = 0;

	PVDA_ASSERT(PVDA_EQ(int, pvda_znx_mp_to_znx(&out, mp), PVDA_STATUS_INVALID_ARGUMENT));
	PVDA_ASSERT(PVDA_EQ(i64, out.ptr[0], 0));
	PVDA_ASSERT(PVDA_EQ(i64, out.ptr[1], INT64_MIN));

	pvda_znx_mp_free(mp);
}

// =============================================
// |                                           |
// |              MP <-> Biv                   |
// |                                           |
// =============================================

PVDA_TEST_P(znx_mp, single_limb_value, PvdaTstParams, default_params_fn)
{
	INIT_PVDA_PARAMS_GLWE(param);
	const uint64_t nn    = params_glwe->nn;
	const uint64_t kappa = params_glwe->log2_base;
	const uint64_t l     = params_glwe->nb_limbs_mask;
	const uint64_t nw    = words_for_bits(kappa * l);

	// P(X, Y) = Y, i.e. 2^-K as a torus element
	PvdaBiv* pol = pvda_biv_new(module, l, kappa);
	pvda_test_biv_set(&pol->v, 0, 0, 1);

	PvdaZnxMp* mp = pvda_znx_mp_new(nn, nw);
	PVDA_ASSERT(PVDA_EQ(int, pvda_biv_to_znx_mp(module, mp, &pol->v, (int64_t)(64 * nw)), 0));

	// Expect 2^(64 nw - K) in coefficient 0 and 0 elsewhere
	uint64_t bit = 64 * nw - kappa;
	for (uint64_t w = 0; w < nw; ++w)
		PVDA_ASSERT_MSG(PVDA_EQ(u64, mp->ptr[w], w == bit / 64 ? 1ULL << (bit % 64) : 0), "word %" PRIu64, w);
	for (uint64_t i = nw; i < nn * nw; ++i) PVDA_ASSERT(PVDA_EQ(u64, mp->ptr[i], 0));

	// And back
	PvdaBiv* back = pvda_biv_new(module, l, kappa);
	PVDA_ASSERT(PVDA_EQ(int, pvda_znx_mp_to_biv(module, &back->v, mp, (int64_t)(64 * nw)), 0));
	PVDA_ASSERT(pvda_test_biv_is_equal(&back->v, &pol->v));

	pvda_biv_free(pol);
	pvda_biv_free(back);
	pvda_znx_mp_free(mp);
	DELETE_PVDA_PARAMS_GLWE;
}

// Normalized biv -> MP -> biv is exact as soon as the MP coefficients hold K * l_a bits.
PVDA_TEST_P(znx_mp, biv_round_trip_exact, PvdaTstParams, default_params_fn)
{
	INIT_PVDA_PARAMS_GLWE(param);
	const uint64_t nn = params_glwe->nn;
	const uint64_t l  = params_glwe->nb_limbs_mask;
	const uint64_t nw = words_for_bits(params_glwe->log2_base * l);

	PvdaBiv* pol  = pvda_biv_new(module, l, params_glwe->log2_base);
	PvdaBiv* back = pvda_biv_new(module, l, params_glwe->log2_base);
	PvdaZnxMp* mp = pvda_znx_mp_new(nn, nw);
	random_normalized_biv(module, &pol->v);

	PVDA_ASSERT(PVDA_EQ(int, pvda_biv_to_znx_mp(module, mp, &pol->v, (int64_t)(64 * nw)), 0));
	PVDA_ASSERT(PVDA_EQ(int, pvda_znx_mp_to_biv(module, &back->v, mp, (int64_t)(64 * nw)), 0));

	const int64_t* got      = pvda_test_biv_coefs(&back->v);
	const int64_t* expected = pvda_test_biv_coefs(&pol->v);
	for (uint64_t i = 0; i < l * nn; ++i)
		PVDA_ASSERT_MSG(PVDA_EQ(i64, got[i], expected[i]), "limb %" PRIu64 " coef %" PRIu64, i / nn, i % nn);

	pvda_biv_free(pol);
	pvda_biv_free(back);
	pvda_znx_mp_free(mp);
	DELETE_PVDA_PARAMS_GLWE;
}

// MP -> biv -> MP with bit_offset = K * l_a keeps exactly the K * l_a low bits (a / 2^(K l_a) mod 1).
PVDA_TEST_P(znx_mp, mp_round_trip_mod_one, PvdaTstParams, default_params_fn)
{
	INIT_PVDA_PARAMS_GLWE(param);
	const uint64_t nn   = params_glwe->nn;
	const uint64_t bits = params_glwe->log2_base * params_glwe->nb_limbs_mask;
	const uint64_t nw   = words_for_bits(bits) + 1;  // one more word than needed: holds an integer part

	PvdaZnxMp* mp   = pvda_znx_mp_new(nn, nw);
	PvdaZnxMp* back = pvda_znx_mp_new(nn, nw);
	PvdaBiv* pol    = pvda_biv_new(module, params_glwe->nb_limbs_mask, params_glwe->log2_base);
	PVDA_ASSERT(PVDA_EQ(int, pvda_znx_mp_sample_uniform(pvda_test_rng(), mp), 0));

	PVDA_ASSERT(PVDA_EQ(int, pvda_znx_mp_to_biv(module, &pol->v, mp, (int64_t)bits), 0));
	PVDA_ASSERT(PVDA_EQ(int, pvda_biv_to_znx_mp(module, back, &pol->v, (int64_t)bits), 0));

	for (uint64_t p = 0; p < nn; ++p)
		for (uint64_t w = 0; w < nw; ++w)
		{
			uint64_t lo   = 64 * w;
			uint64_t keep = bits <= lo ? 0 : (bits - lo >= 64 ? UINT64_MAX : (1ULL << (bits - lo)) - 1);
			PVDA_ASSERT_MSG(PVDA_EQ(u64, back->ptr[p * nw + w] & keep, mp->ptr[p * nw + w] & keep),
			                "coef %" PRIu64 " word %" PRIu64, p, w);
		}

	pvda_znx_mp_free(mp);
	pvda_znx_mp_free(back);
	pvda_biv_free(pol);
	DELETE_PVDA_PARAMS_GLWE;
}

// With one word and K * l_a <= 64, the MP torus representation matches pvda_biv_to_tnx.
PVDA_TEST_P(znx_mp, matches_tnx_on_one_word, PvdaTstParams, default_params_fn)
{
	INIT_PVDA_PARAMS_GLWE(param);
	const uint64_t nn = params_glwe->nn;
	if (params_glwe->log2_base * params_glwe->nb_limbs_mask > 64)
	{
		DELETE_PVDA_PARAMS_GLWE;
		PVDA_SKIP("pvda_biv_to_tnx is not exact when K * l_a > 64");
	}

	PvdaBiv* pol  = pvda_biv_new(module, params_glwe->nb_limbs_mask, params_glwe->log2_base);
	PvdaTnx* tnx  = pvda_tnx_new(nn);
	PvdaZnxMp* mp = pvda_znx_mp_new(nn, 1);
	random_normalized_biv(module, &pol->v);

	PVDA_ASSERT(PVDA_EQ(int, pvda_biv_to_tnx(module, tnx, &pol->v, 0), 0));
	PVDA_ASSERT(PVDA_EQ(int, pvda_biv_to_znx_mp(module, mp, &pol->v, 64), 0));
	for (uint64_t p = 0; p < nn; ++p) PVDA_ASSERT_MSG(PVDA_EQ(u64, mp->ptr[p], tnx->ptr[p]), "coef %" PRIu64, p);

	pvda_biv_free(pol);
	pvda_tnx_free(tnx);
	pvda_znx_mp_free(mp);
	DELETE_PVDA_PARAMS_GLWE;
}

// Rounding: the bits below the last limb are rounded to the nearest, ties up.
PVDA_TEST(znx_mp, to_biv_rounds_to_nearest)
{
	// K = 8, l = 2: 16 bits of precision. Read 3-word values as torus elements (bit_offset = 192).
	const uint64_t nn   = 16;
	PvdaBackend* module = pvda_test_backend(nn);
	PVDA_ASSERT(module != NULL);

	PvdaZnxMp* mp = pvda_znx_mp_new(nn, 3);
	PvdaBiv* pol  = pvda_biv_new(module, 2, 8);

	// coef 0: 2^-16 + 2^-17 (tie) -> rounds up to 2 * 2^-16 -> limbs (0, 2)
	mp->ptr[0 * 3 + 2] = (1ULL << 48) + (1ULL << 47);
	// coef 1: 2^-16 + 2^-17 - 2^-192 (just below the tie) -> 2^-16 -> limbs (0, 1)
	mp->ptr[1 * 3 + 0] = UINT64_MAX;
	mp->ptr[1 * 3 + 1] = UINT64_MAX;
	mp->ptr[1 * 3 + 2] = (1ULL << 48) + (1ULL << 47) - 1;
	// coef 2: -2^-16 -> limbs (0, -1)
	mp->ptr[2 * 3 + 0] = 0;
	mp->ptr[2 * 3 + 1] = 0;
	mp->ptr[2 * 3 + 2] = (uint64_t)(-(int64_t)(1ULL << 48));
	// coef 3: 1/2 - 2^-17 (rounds to 1/2) -> carries up to -2^-1 -> limbs (-128, 0)
	mp->ptr[3 * 3 + 2] = (1ULL << 63) - (1ULL << 47);

	PVDA_ASSERT(PVDA_EQ(int, pvda_znx_mp_to_biv(module, &pol->v, mp, 192), 0));
	const int64_t* coefs = pvda_test_biv_coefs(&pol->v);
	PVDA_ASSERT(PVDA_EQ(i64, coefs[0], 0));
	PVDA_ASSERT(PVDA_EQ(i64, coefs[nn + 0], 2));
	PVDA_ASSERT(PVDA_EQ(i64, coefs[1], 0));
	PVDA_ASSERT(PVDA_EQ(i64, coefs[nn + 1], 1));
	PVDA_ASSERT(PVDA_EQ(i64, coefs[2], 0));
	PVDA_ASSERT(PVDA_EQ(i64, coefs[nn + 2], -1));
	PVDA_ASSERT(PVDA_EQ(i64, coefs[3], -128));
	PVDA_ASSERT(PVDA_EQ(i64, coefs[nn + 3], 0));

	pvda_znx_mp_free(mp);
	pvda_biv_free(pol);
	pvda_backend_free(module);
}

PVDA_TEST(znx_mp, rejects_dimension_mismatch)
{
	PvdaBackend* module = pvda_test_backend(16);
	PVDA_ASSERT(module != NULL);
	PvdaZnxMp* mp = pvda_znx_mp_new(8, 1);  // nn != 16
	PvdaBiv* pol  = pvda_biv_new(module, 2, 8);

	PVDA_ASSERT(PVDA_EQ(int, pvda_znx_mp_to_biv(module, &pol->v, mp, 64), PVDA_STATUS_SIZE_MISMATCH));
	PVDA_ASSERT(PVDA_EQ(int, pvda_biv_to_znx_mp(module, mp, &pol->v, 64), PVDA_STATUS_SIZE_MISMATCH));

	pvda_znx_mp_free(mp);
	pvda_biv_free(pol);
	pvda_backend_free(module);
}
