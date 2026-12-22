#include <inttypes.h>
#include <math.h>
#include <stdint.h>
#include <stdlib.h>

#include "common/complex_internal.h"
#include "common/math_internal.h"
#include "hefp/encoder_private.h"
#include "hefp_utils.h"
#include "pvda/common/status.h"
#include "pvda/hefp/encoder.h"
#include "pvda/poly/biv.h"
#include "pvda/poly/univ.h"
#include "pvda_test.h"
#include "test_utils.h"

/** @brief n slots with real and imaginary parts uniform in [-1, 1). */
static PvdaComplex* new_slots(uint64_t n)
{
	PvdaComplex* res = malloc(n * sizeof(PvdaComplex));
	PVDA_ASSERT(res != NULL);
	for (uint64_t i = 0; i < n; ++i)
	{
		res[i].re = ldexp((double)(pvda_test_rand64() >> 11), -52) - 1.0;
		res[i].im = ldexp((double)(pvda_test_rand64() >> 11), -52) - 1.0;
	}
	return res;
}

static double max_distance(const PvdaComplex* a, const PvdaComplex* b, uint64_t n)
{
	double max = 0;
	for (uint64_t i = 0; i < n; ++i) max = fmax(max, pvdai_complex_get_abs(pvdai_complex_sub(a[i], b[i])));
	return max;
}

// =============================================
// |                                           |
// |              Transforms                   |
// |                                           |
// =============================================

PVDA_TEST(hefp_transform, matches_the_definition)
{
	static const uint64_t sizes[] = {2, 4, 8, 64, 1024};
	for (size_t s = 0; s < sizeof(sizes) / sizeof(sizes[0]); ++s)
	{
		uint64_t nn              = sizes[s];
		PvdaHefpEncoder* encoder = pvda_hefp_encoder_new(nn);
		PvdaComplex* in          = new_slots(nn / 2);
		PvdaComplex* out         = new_slots(nn / 2);
		PvdaRnx* fast            = pvda_rnx_new(nn);
		PvdaRnx* slow            = pvda_rnx_new(nn);
		PVDA_ASSERT(encoder && fast && slow);

		PVDA_ASSERT(pvdai_hefp_slots_to_rnx(encoder, fast, in, nn / 2) == 0);
		pvda_test_hefp_slots_to_rnx(slow, in);
		for (uint64_t i = 0; i < nn; ++i)
			PVDA_ASSERT_MSG(fabs(fast->ptr[i] - slow->ptr[i]) < 1e-11, "nn %" PRIu64 " coefficient %" PRIu64, nn, i);

		PVDA_ASSERT(pvdai_hefp_rnx_to_slots(encoder, out, slow, nn / 2) == 0);
		PVDA_ASSERT(max_distance(out, in, nn / 2) < 1e-12 * (double)nn);
		pvda_test_hefp_rnx_to_slots(out, fast);
		PVDA_ASSERT(max_distance(out, in, nn / 2) < 1e-12 * (double)nn);

		pvda_rnx_free(slow);
		pvda_rnx_free(fast);
		free(out);
		free(in);
		pvda_hefp_encoder_free(encoder);
	}
}

PVDA_TEST(hefp_transform, full_scale)
{
	const uint64_t nn        = 16384;
	PvdaHefpEncoder* encoder = pvda_hefp_encoder_new(nn);
	PvdaComplex* in          = new_slots(nn / 2);
	PvdaComplex* out         = new_slots(nn / 2);
	PvdaRnx* a               = pvda_rnx_new(nn);
	PVDA_ASSERT(encoder && a);
	PVDA_ASSERT(pvdai_hefp_slots_to_rnx(encoder, a, in, nn / 2) == 0);
	for (int i = 0; i < 16; ++i)
	{
		uint64_t j       = pvda_test_rand64() % (nn / 2);
		PvdaComplex slot = pvda_test_hefp_get_slot(a, j);
		PVDA_ASSERT_MSG(pvdai_complex_get_abs(pvdai_complex_sub(slot, in[j])) < 1e-9, "slot %" PRIu64, j);
	}
	PVDA_ASSERT(pvdai_hefp_rnx_to_slots(encoder, out, a, nn / 2) == 0);
	PVDA_ASSERT(max_distance(out, in, nn / 2) < 1e-9);
	pvda_rnx_free(a);
	free(out);
	free(in);
	pvda_hefp_encoder_free(encoder);
}

PVDA_TEST(hefp_transform, known_polynomials)
{
	const uint64_t nn        = 16;
	PvdaHefpEncoder* encoder = pvda_hefp_encoder_new(nn);
	PvdaRnx* a               = pvda_rnx_new(nn);
	PVDA_ASSERT(encoder && a);
	PvdaComplex v[8];

	// The zero polynomial
	PVDA_ASSERT(pvdai_hefp_rnx_to_slots(encoder, v, a, nn / 2) == 0);
	for (uint64_t j = 0; j < nn / 2; ++j) PVDA_ASSERT(PVDA_EQ(dbl, pvdai_complex_get_abs(v[j]), 0.0));

	// The constant 1
	a->ptr[0] = 1;
	PVDA_ASSERT(pvdai_hefp_rnx_to_slots(encoder, v, a, nn / 2) == 0);
	for (uint64_t j = 0; j < nn / 2; ++j)
		PVDA_ASSERT(pvdai_complex_get_abs(pvdai_complex_sub(v[j], (PvdaComplex){1, 0})) < 1e-12);

	// X evaluates to the primitive 2N-th roots exp(i pi 5^j / N)
	a->ptr[0]   = 0;
	a->ptr[1]   = 1;
	uint64_t pw = 1;
	PVDA_ASSERT(pvdai_hefp_rnx_to_slots(encoder, v, a, nn / 2) == 0);
	for (uint64_t j = 0; j < nn / 2; ++j)
	{
		PvdaComplex root = pvdai_complex_get_unit(PVDA_PI * (double)pw / (double)nn);
		PVDA_ASSERT_MSG(pvdai_complex_get_abs(pvdai_complex_sub(v[j], root)) < 1e-12, "slot %" PRIu64, j);
		pw = (pw * 5) % (2 * nn);
	}
	pvda_rnx_free(a);
	pvda_hefp_encoder_free(encoder);
}

/** @brief res = a · b mod X^N + 1. */
static void negacyclic_mul(PvdaRnx* res, const PvdaRnx* a, const PvdaRnx* b)
{
	const uint64_t nn = res->nn;
	for (uint64_t i = 0; i < nn; ++i) res->ptr[i] = 0;
	for (uint64_t i = 0; i < nn; ++i)
		for (uint64_t j = 0; j < nn; ++j) res->ptr[(i + j) % nn] += (i + j < nn ? 1 : -1) * a->ptr[i] * b->ptr[j];
}

PVDA_TEST(hefp_transform, any_number_of_slots)
{
	const uint64_t nn        = 256;
	PvdaHefpEncoder* encoder = pvda_hefp_encoder_new(nn);
	PvdaRnx* a               = pvda_rnx_new(nn);
	PvdaRnx* b               = pvda_rnx_new(nn);
	PvdaRnx* prod            = pvda_rnx_new(nn);
	PVDA_ASSERT(encoder && a && b && prod);
	for (uint64_t n = 1; n <= nn / 2; n *= 2)
	{
		PvdaComplex* x    = new_slots(n);
		PvdaComplex* y    = new_slots(n);
		PvdaComplex* out  = new_slots(n);
		PvdaComplex* full = new_slots(nn / 2);
		PVDA_ASSERT(pvdai_hefp_slots_to_rnx(encoder, a, x, n) == 0);
		PVDA_ASSERT(pvdai_hefp_slots_to_rnx(encoder, b, y, n) == 0);

		// The N/2 slots of the polynomial are the n encoded ones, repeated
		pvda_test_hefp_rnx_to_slots(full, a);
		for (uint64_t j = 0; j < nn / 2; ++j)
			PVDA_ASSERT_MSG(pvdai_complex_get_abs(pvdai_complex_sub(full[j], x[j % n])) < 1e-10,
			                "%" PRIu64 " slots, slot %" PRIu64, n, j);

		// The product is slot by slot
		negacyclic_mul(prod, a, b);
		PVDA_ASSERT(pvdai_hefp_rnx_to_slots(encoder, out, prod, n) == 0);
		for (uint64_t j = 0; j < n; ++j) x[j] = pvdai_complex_mul(x[j], y[j]);
		PVDA_ASSERT_MSG(max_distance(out, x, n) < 1e-10, "%" PRIu64 " slots", n);

		free(full);
		free(out);
		free(y);
		free(x);
	}
	pvda_rnx_free(prod);
	pvda_rnx_free(b);
	pvda_rnx_free(a);
	pvda_hefp_encoder_free(encoder);
}

// =============================================
// |                                           |
// |              Encoding                     |
// |                                           |
// =============================================

PVDA_TEST(hefp_encoder, rejects_invalid_parameters)
{
	PVDA_ASSERT(pvda_hefp_encoder_new(0) == NULL);
	PVDA_ASSERT(pvda_hefp_encoder_new(1) == NULL);
	PVDA_ASSERT(pvda_hefp_encoder_new(12) == NULL);
	PVDA_ASSERT(pvda_hefp_encoder_new(UINT64_C(1) << 63) == NULL);
	pvda_hefp_encoder_free(NULL);

	PvdaBackend* module      = pvda_test_backend(16);
	PvdaHefpEncoder* encoder = pvda_hefp_encoder_new(16);
	PvdaHefpEncoder* other   = pvda_hefp_encoder_new(8);
	PvdaBiv* biv             = pvda_biv_new(module, 3, 19);
	PVDA_ASSERT(encoder && other && biv);
	PvdaComplex slots[16]            = {{0, 0}};
	static const uint64_t nb_slots[] = {0, 3, 16};
	for (size_t i = 0; i < sizeof(nb_slots) / sizeof(nb_slots[0]); ++i)
	{
		uint64_t n = nb_slots[i];
		PVDA_ASSERT(
		    PVDA_EQ(int, pvda_hefp_encode(module, &biv->v, encoder, slots, n, 0), PVDA_STATUS_INVALID_ARGUMENT));
		PVDA_ASSERT(
		    PVDA_EQ(int, pvda_hefp_decode(module, slots, encoder, &biv->v, n, 0), PVDA_STATUS_INVALID_ARGUMENT));
	}
	PVDA_ASSERT(PVDA_EQ(int, pvda_hefp_encode(module, &biv->v, other, slots, 4, 0), PVDA_STATUS_SIZE_MISMATCH));
	PVDA_ASSERT(PVDA_EQ(int, pvda_hefp_decode(module, slots, other, &biv->v, 4, 0), PVDA_STATUS_SIZE_MISMATCH));
	PVDA_ASSERT(
	    PVDA_EQ(int, pvda_hefp_encode(module, &biv->v, encoder, slots, 8, INT64_MIN), PVDA_STATUS_INVALID_ARGUMENT));
	PVDA_ASSERT(
	    PVDA_EQ(int, pvda_hefp_decode(module, slots, encoder, &biv->v, 8, INT64_MIN), PVDA_STATUS_INVALID_ARGUMENT));
	pvda_biv_free(biv);
	pvda_hefp_encoder_free(other);
	pvda_hefp_encoder_free(encoder);
	pvda_backend_free(module);
}

static PvdaTestParamTable hefp_params_fn(void)
{
	static PvdaTstParams params[] = {{.nn = 64, .k = 1, .kappa = 19, .nb_limbs = 8}};
	return PVDA_TEST_PARAMS(params);
}

/** @brief Encodes and encrypts min_slots, 2 * min_slots, ..., N/2 values at several scales. */
static void check_encrypted_round_trip(PvdaTstParams* param, uint64_t min_slots)
{
	INIT_PVDA_PARAMS_GLWE(param);
	uint64_t nn              = params_glwe->nn;
	PvdaHefpEncoder* encoder = pvda_hefp_encoder_new(nn);
	PvdaBiv* biv             = pvda_biv_new(module, params_glwe->nb_limbs_mask, params_glwe->log2_base);
	PVDA_ASSERT(encoder && biv);

	int precision_bits = (int)(params_glwe->log2_base * params_glwe->nb_limbs_mask);
	for (uint64_t n = min_slots; n <= nn / 2; n *= 2)
	{
		for (int log2_scale = -9; log2_scale <= 3; log2_scale += 3)
		{
			PvdaComplex* in  = new_slots(n);
			PvdaComplex* out = new_slots(n);
			// The coefficients are at most sqrt(2) times the slots: this keeps them below 1/4 once scaled
			double size = log2_scale > -3 ? ldexp(1, -3 - log2_scale) : 1;
			for (uint64_t j = 0; j < n; ++j) in[j] = (PvdaComplex){size * in[j].re, size * in[j].im};

			PVDA_ASSERT(pvda_hefp_encode(module, &biv->v, encoder, in, n, log2_scale) == 0);
			PVDA_ASSERT(pvda_hefp_decode(module, out, encoder, &biv->v, n, log2_scale) == 0);
			double floor_err = ldexp((double)n, 2 - precision_bits - log2_scale) + 1e-9;
			PVDA_ASSERT_MSG(max_distance(out, in, n) < floor_err, "%" PRIu64 " slots, scale 2^%d", n, log2_scale);

			// Noise below 2^(6 - precision_bits) per coefficient, summed over 2n coefficients
			pvda_test_glwe_round_trip(module, params_glwe, &noise, &biv->v, &biv->v);
			PVDA_ASSERT(pvda_hefp_decode(module, out, encoder, &biv->v, n, log2_scale) == 0);
			double err = max_distance(out, in, n);
			PVDA_ASSERT_MSG(err < ldexp((double)n, 8 - precision_bits - log2_scale) + 1e-9,
			                "%" PRIu64 " slots, scale 2^%d: error %g", n, log2_scale, err);
			free(out);
			free(in);
		}
	}
	pvda_biv_free(biv);
	pvda_hefp_encoder_free(encoder);
	DELETE_PVDA_PARAMS_GLWE;
}

PVDA_TEST_P(hefp_encoder, encrypted_round_trip, PvdaTstParams, hefp_params_fn) { check_encrypted_round_trip(param, 1); }

PVDA_TEST_P(hefp_encoder, full_scale, PvdaTstParams, full_scale_params_fn)
{
	check_encrypted_round_trip(param, param->nn / 2);
}
