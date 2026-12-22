#include <inttypes.h>
#include <stdint.h>
#include <stdlib.h>
#include <string.h>

#include "heint/encoder_private.h"
#include "pvda/common/status.h"
#include "pvda/heint/encoder.h"
#include "pvda/poly/biv.h"
#include "pvda_test.h"
#include "test_utils.h"

/** @brief Ring dimensions and moduli, up to the largest prime below 2^31 with t = 1 mod 2048. */
static const struct
{
	uint64_t nn;
	uint64_t t;
} cases[] = {{2, 5}, {8, 17}, {1024, 12289}, {1024, 4085761}, {1024, 2147473409}};
#define NB_CASES (sizeof(cases) / sizeof(cases[0]))

/** @brief nn random slots modulo t, the first two being 0 and t - 1. */
static uint64_t* new_slots(uint64_t nn, uint64_t t)
{
	uint64_t* res = malloc(nn * sizeof(uint64_t));
	PVDA_ASSERT(res != NULL);
	for (uint64_t i = 0; i < nn; ++i) res[i] = pvda_test_rand64() % t;
	res[0] = 0;
	res[1] = t - 1;
	return res;
}

static void assert_same_slots(const uint64_t* a, const uint64_t* b, uint64_t nn, uint64_t t)
{
	for (uint64_t i = 0; i < nn; ++i)
		PVDA_ASSERT_MSG(PVDA_EQ(u64, a[i], b[i]), "slot %" PRIu64 " of %" PRIu64 ", t = %" PRIu64, i, nn, t);
}

// =============================================
// |                                           |
// |              Transforms                   |
// |                                           |
// =============================================

PVDA_TEST(heint_transform, round_trip)
{
	for (size_t c = 0; c < NB_CASES; ++c)
	{
		uint64_t nn = cases[c].nn, t = cases[c].t;
		PvdaHeintEncoder* encoder = pvda_heint_encoder_new(nn, t);
		uint64_t* in              = new_slots(nn, t);
		uint64_t* coefs           = malloc(nn * sizeof(uint64_t));
		uint64_t* out             = malloc(nn * sizeof(uint64_t));
		PVDA_ASSERT(encoder && coefs && out);

		PVDA_ASSERT(pvdai_heint_slots_to_coef(encoder, coefs, in) == 0);
		for (uint64_t i = 0; i < nn; ++i) PVDA_ASSERT(PVDA_LT(u64, coefs[i], t));
		PVDA_ASSERT(pvdai_heint_coef_to_slots(encoder, out, coefs) == 0);
		assert_same_slots(out, in, nn, t);

		// In place
		memcpy(out, in, nn * sizeof(uint64_t));
		PVDA_ASSERT(pvdai_heint_slots_to_coef(encoder, out, out) == 0);
		assert_same_slots(out, coefs, nn, t);
		PVDA_ASSERT(pvdai_heint_coef_to_slots(encoder, out, out) == 0);
		assert_same_slots(out, in, nn, t);

		free(out);
		free(coefs);
		free(in);
		pvda_heint_encoder_free(encoder);
	}
}

PVDA_TEST(heint_transform, slots_are_evaluations)
{
	const uint64_t nn = 16, t = 97;
	PvdaHeintEncoder* encoder = pvda_heint_encoder_new(nn, t);
	PVDA_ASSERT(encoder != NULL);
	uint64_t a[16], slots[16];
	for (uint64_t i = 0; i < nn; ++i) a[i] = pvda_test_rand64() % t;
	PVDA_ASSERT(pvdai_heint_coef_to_slots(encoder, slots, a) == 0);

	uint64_t root = pvdai_ntt_get_root(nn, t), pw = 1;
	for (uint64_t j = 0; j < nn / 2; ++j)
	{
		uint64_t x = 1, x_inv = 1, pos = 0, neg = 0;
		for (uint64_t i = 0; i < pw; ++i) x = x * root % t;
		for (uint64_t i = 0; i < 2 * nn - pw; ++i) x_inv = x_inv * root % t;
		for (uint64_t i = nn; i-- > 0;)
		{
			pos = (pos * x + a[i]) % t;
			neg = (neg * x_inv + a[i]) % t;
		}
		PVDA_ASSERT(PVDA_EQ(u64, slots[j], pos));
		PVDA_ASSERT(PVDA_EQ(u64, slots[j + nn / 2], neg));
		pw = pw * 5 % (2 * nn);
	}
	pvda_heint_encoder_free(encoder);
}

// =============================================
// |                                           |
// |              Encoding                     |
// |                                           |
// =============================================

PVDA_TEST(heint_encoder, round_trip)
{
	for (size_t c = 0; c < NB_CASES; ++c)
	{
		uint64_t nn = cases[c].nn, t = cases[c].t;
		PvdaBackend* module       = pvda_test_backend(nn);
		PvdaHeintEncoder* encoder = pvda_heint_encoder_new(nn, t);
		PvdaBiv* biv              = pvda_biv_new(module, 3, 19);
		uint64_t* in              = new_slots(nn, t);
		uint64_t* out             = malloc(nn * sizeof(uint64_t));
		PVDA_ASSERT(encoder && biv && out);

		PVDA_ASSERT(pvda_heint_encode(module, &biv->v, encoder, in) == 0);
		PVDA_ASSERT(pvda_heint_decode(module, out, encoder, &biv->v) == 0);
		assert_same_slots(out, in, nn, t);

		// All zeros encode to the zero polynomial
		memset(in, 0, nn * sizeof(uint64_t));
		PVDA_ASSERT(pvda_heint_encode(module, &biv->v, encoder, in) == 0);
		const int64_t* coefs = pvda_test_biv_coefs(&biv->v);
		for (uint64_t i = 0; i < biv->v.nb_limbs * nn; ++i) PVDA_ASSERT(PVDA_EQ(i64, coefs[i], 0));

		free(out);
		free(in);
		pvda_biv_free(biv);
		pvda_heint_encoder_free(encoder);
		pvda_backend_free(module);
	}
}

PVDA_TEST(heint_encoder, decodes_sums_without_normalization)
{
	const uint64_t nn = 16, t = 2147473409;
	PvdaBackend* module       = pvda_test_backend(nn);
	PvdaHeintEncoder* encoder = pvda_heint_encoder_new(nn, t);
	PvdaBiv* biv              = pvda_biv_new(module, 3, 19);
	PvdaBiv* sum              = pvda_biv_new(module, 3, 19);
	PVDA_ASSERT(encoder && biv && sum);
	for (int r = 0; r < 500; ++r)
	{
		uint64_t expected[16] = {0}, out[16];
		PVDA_ASSERT(pvda_biv_zero(module, &sum->v) == 0);
		for (int i = 0; i < 8; ++i)
		{
			uint64_t* slots = new_slots(nn, t);
			PVDA_ASSERT(pvda_heint_encode(module, &biv->v, encoder, slots) == 0);
			PVDA_ASSERT(pvda_biv_add(module, &sum->v, &sum->v, &biv->v) == 0);
			for (uint64_t j = 0; j < nn; ++j) expected[j] = (expected[j] + slots[j]) % t;
			free(slots);
		}
		PVDA_ASSERT(pvda_heint_decode(module, out, encoder, &sum->v) == 0);
		assert_same_slots(out, expected, nn, t);
	}
	pvda_biv_free(sum);
	pvda_biv_free(biv);
	pvda_heint_encoder_free(encoder);
	pvda_backend_free(module);
}

PVDA_TEST(heint_encoder, rejects_too_few_limbs)
{
	PvdaBackend* module       = pvda_test_backend(1024);
	PvdaHeintEncoder* encoder = pvda_heint_encoder_new(1024, 12289);
	uint64_t* slots           = new_slots(1024, 12289);
	uint64_t* out             = malloc(1024 * sizeof(uint64_t));
	PvdaBiv* small            = pvda_biv_new(module, 2, 7);
	PvdaBiv* large            = pvda_biv_new(module, 3, 5);
	PVDA_ASSERT(encoder && out && small && large);
	PVDA_ASSERT(PVDA_EQ(int, pvda_heint_encode(module, &small->v, encoder, slots), PVDA_STATUS_INVALID_ARGUMENT));
	PVDA_ASSERT(pvda_heint_encode(module, &large->v, encoder, slots) == 0);
	PVDA_ASSERT(pvda_heint_decode(module, out, encoder, &large->v) == 0);
	assert_same_slots(out, slots, 1024, 12289);
	pvda_biv_free(large);
	pvda_biv_free(small);
	free(out);
	free(slots);
	pvda_heint_encoder_free(encoder);
	pvda_backend_free(module);
}

PVDA_TEST(heint_encoder, rejects_invalid_parameters)
{
	// Ring dimensions
	PVDA_ASSERT(pvda_heint_encoder_new(0, 17) == NULL);
	PVDA_ASSERT(pvda_heint_encoder_new(1, 17) == NULL);
	PVDA_ASSERT(pvda_heint_encoder_new(6, 13) == NULL);
	PVDA_ASSERT(pvda_heint_encoder_new(UINT64_C(1) << 63, 17) == NULL);
	// Moduli
	PVDA_ASSERT(pvda_heint_encoder_new(8, 0) == NULL);
	PVDA_ASSERT(pvda_heint_encoder_new(8, 1) == NULL);
	PVDA_ASSERT(pvda_heint_encoder_new(8, 2) == NULL);
	PVDA_ASSERT(pvda_heint_encoder_new(8, 19) == NULL);          // a prime, but not 1 mod 16
	PVDA_ASSERT(pvda_heint_encoder_new(8, 33) == NULL);          // 1 mod 16, but not a prime
	PVDA_ASSERT(pvda_heint_encoder_new(8, 2147483713) == NULL);  // a prime, 1 mod 16, above 2^31
	PVDA_ASSERT(pvda_heint_encoder_new(8, (UINT64_C(1) << 32) + 1) == NULL);
	pvda_heint_encoder_free(NULL);
}

PVDA_TEST(heint_encoder, rejects_another_ring_dimension)
{
	PvdaBackend* module       = pvda_test_backend(16);
	PvdaHeintEncoder* encoder = pvda_heint_encoder_new(8, 17);
	PvdaBiv* biv              = pvda_biv_new(module, 3, 19);
	PVDA_ASSERT(encoder && biv);
	uint64_t slots[16] = {0};
	PVDA_ASSERT(PVDA_EQ(int, pvda_heint_encode(module, &biv->v, encoder, slots), PVDA_STATUS_SIZE_MISMATCH));
	PVDA_ASSERT(PVDA_EQ(int, pvda_heint_decode(module, slots, encoder, &biv->v), PVDA_STATUS_SIZE_MISMATCH));
	pvda_biv_free(biv);
	pvda_heint_encoder_free(encoder);
	pvda_backend_free(module);
}

/** @brief The smallest prime t = 1 mod 2N. */
static uint64_t smallest_modulus(uint64_t nn)
{
	for (uint64_t t = 2 * nn + 1;; t += 2 * nn)
	{
		int prime = 1;
		for (uint64_t d = 3; d * d <= t && prime; d += 2) prime = (t % d) != 0;
		if (prime) return t;
	}
}

static PvdaTestParamTable heint_params_fn(void)
{
	static PvdaTstParams params[] = {{.nn = 64, .k = 1, .kappa = 19, .nb_limbs = 8}};
	return PVDA_TEST_PARAMS(params);
}

PVDA_TEST_P(heint_encoder, encrypted_round_trip, PvdaTstParams, heint_params_fn)
{
	INIT_PVDA_PARAMS_GLWE(param);
	uint64_t nn = params_glwe->nn, t = smallest_modulus(nn);
	PvdaHeintEncoder* encoder = pvda_heint_encoder_new(nn, t);
	PvdaBiv* biv              = pvda_biv_new(module, params_glwe->nb_limbs_mask, params_glwe->log2_base);
	uint64_t* in              = new_slots(nn, t);
	uint64_t* out             = malloc(nn * sizeof(uint64_t));
	PVDA_ASSERT(encoder && biv && out);

	PVDA_ASSERT(pvda_heint_encode(module, &biv->v, encoder, in) == 0);
	pvda_test_glwe_round_trip(module, params_glwe, &noise, &biv->v, &biv->v);
	PVDA_ASSERT(pvda_heint_decode(module, out, encoder, &biv->v) == 0);
	assert_same_slots(out, in, nn, t);

	free(out);
	free(in);
	pvda_biv_free(biv);
	pvda_heint_encoder_free(encoder);
	DELETE_PVDA_PARAMS_GLWE;
}
