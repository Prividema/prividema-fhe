#include <float.h>
#include <inttypes.h>
#include <math.h>
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#include "adapter/backend_internal.h"
#include "pvda/common/status.h"
#include "pvda/glwe/params.h"
#include "pvda/poly/biv.h"
#include "pvda/poly/sample.h"
#include "pvda/poly/univ.h"
#include "pvda_test.h"
#include "test_utils.h"

PvdaTstParams params = {1024, 1, 4, 4, 0, -7};
//! COMMON PART (begin)

static void check_coef_dft_round_trip(PvdaTstParams* param)
{
	INIT_PVDA_PARAMS_GLWE(param);

	PvdaZnx* a          = pvda_znx_new(params_glwe->nn);
	PvdaZnx* a_t        = pvda_znx_new(params_glwe->nn);
	PvdaZnxDft* res_dft = pvda_znx_dft_new(module);

	pvda_znx_sample_uniform_pow2(pvda_test_rng(), a, 8);

	pvda_znx_coef_to_dft(module, res_dft, a);
	pvda_znx_dft_to_coef(module, a_t, res_dft);

	for (uint64_t i = 0; i < params_glwe->nn; ++i)
	{
		PVDA_ASSERT(PVDA_EQ(i64, a_t->ptr[i], a->ptr[i]));
	}
	pvda_znx_free(a);
	pvda_znx_free(a_t);
	pvda_znx_dft_free(module, res_dft);

	DELETE_PVDA_PARAMS_GLWE;
}

PVDA_TEST_P(coef_dft_back_forth, basic, PvdaTstParams, default_params_fn) { check_coef_dft_round_trip(param); }

PVDA_TEST_P(coef_dft_back_forth, full_scale, PvdaTstParams, full_scale_params_fn) { check_coef_dft_round_trip(param); }

PVDA_TEST(tnx_rnx_encoding, known_bounded_values)
{
	double rnx_values[4]   = {0, -0.25, 0.25, -0.5};
	uint64_t tnx_values[4] = {0, 0xc000000000000000L, 0x4000000000000000L, 0x8000000000000000L};

	double rnx_computed[4];
	uint64_t tnx_computed[4];

	PVDA_ASSERT(PVDA_EQ(
	    int, pvda_rnx_to_tnx(&(PvdaTnx){.nn = 4, .ptr = tnx_computed}, &(PvdaRnx){.nn = 4, .ptr = rnx_values}), 0));
	PVDA_ASSERT(PVDA_EQ(
	    int, pvda_tnx_to_rnx(&(PvdaRnx){.nn = 4, .ptr = rnx_computed}, &(PvdaTnx){.nn = 4, .ptr = tnx_values}), 0));

	for (size_t i = 0; i < sizeof(rnx_computed) / sizeof(double); ++i)
	{
		PVDA_ASSERT(PVDA_EQ(u64, tnx_values[i], tnx_computed[i]));
		PVDA_ASSERT(PVDA_EQ(dbl, rnx_values[i], rnx_computed[i]));
	}
}

PVDA_TEST(tnx_rnx_encoding, known_outbounded_values)
{
	double rnx_values[5]   = {2, -1.25, 68.25, 0.5, 0.875};
	uint64_t tnx_values[5] = {0, 0xc000000000000000L, 0x4000000000000000L, 0x8000000000000000L, 0xe000000000000000L};

	uint64_t tnx_computed[5];

	PVDA_ASSERT(PVDA_EQ(
	    int, pvda_rnx_to_tnx(&(PvdaTnx){.nn = 5, .ptr = tnx_computed}, &(PvdaRnx){.nn = 5, .ptr = rnx_values}), 0));

	for (size_t i = 0; i < sizeof(tnx_computed) / sizeof(uint64_t); ++i)
	{
		PVDA_ASSERT(PVDA_EQ(u64, tnx_values[i], tnx_computed[i]));
	}
}

PVDA_TEST_P(tnx_rnx_encoding, back_and_forth_rnx, PvdaTstParams, default_params_fn)
{
	INIT_PVDA_PARAMS_GLWE(param);
	uint64_t vec_size = params_glwe->nn;

	PvdaRnx* rnx_values = pvda_rnx_new(params_glwe->nn);
	PvdaTnx* tnx_values = pvda_tnx_new(params_glwe->nn);
	PvdaRnx* rnx_final  = pvda_rnx_new(params_glwe->nn);

	rnx_random_vec(rnx_values, params_glwe);
	for (uint64_t i = 0; i < vec_size; ++i)
	{
		rnx_values->ptr[i] = rnx_values->ptr[i] - floor(rnx_values->ptr[i]);
	}
	pvda_rnx_to_tnx(tnx_values, rnx_values);
	pvda_tnx_to_rnx(rnx_final, tnx_values);

	pvda_assert_polynomial_distance(params_glwe, rnx_final, rnx_values, 3 * DBL_EPSILON, 4 * DBL_EPSILON);

	pvda_rnx_free(rnx_values);
	pvda_tnx_free(tnx_values);
	pvda_rnx_free(rnx_final);

	DELETE_PVDA_PARAMS_GLWE;
}

PVDA_TEST_P(tnx_rnx_encoding, back_and_forth_tnx, PvdaTstParams, default_params_fn)
{
	INIT_PVDA_PARAMS_GLWE(param);
	uint64_t vec_size = params_glwe->nn;

	PvdaRnx* rnx_values = pvda_rnx_new(params_glwe->nn);
	PvdaTnx* tnx_values = pvda_tnx_new(params_glwe->nn);
	PvdaTnx* tnx_final  = pvda_tnx_new(params_glwe->nn);

	uint64_t precision = (1l << (64 - 53));
	pvda_znx_sample_uniform_pow2(pvda_test_rng(), &(PvdaZnx){.nn = vec_size, .ptr = (int64_t*)tnx_values->ptr}, 64);

	pvda_tnx_to_rnx(rnx_values, tnx_values);
	pvda_rnx_to_tnx(tnx_final, rnx_values);

	for (uint64_t i = 0; i < vec_size; ++i)
	{
		uint64_t diff = tnx_final->ptr[i] > tnx_values->ptr[i] ? tnx_final->ptr[i] - tnx_values->ptr[i]
		                                                       : tnx_values->ptr[i] - tnx_final->ptr[i];
		PVDA_ASSERT(PVDA_LE(u64, diff, precision));
	}

	pvda_rnx_free(rnx_values);
	pvda_tnx_free(tnx_values);
	pvda_tnx_free(tnx_final);

	DELETE_PVDA_PARAMS_GLWE;
}

// =============================================
// |                                           |
// |            Allocation and sizes           |
// |                                           |
// =============================================

PVDA_TEST(univ_alloc, every_type_and_size)
{
	static const uint64_t sizes[] = {1, 4, 8, 1024};
	for (size_t s = 0; s < sizeof(sizes) / sizeof(sizes[0]); ++s)
	{
		PvdaZnx* z = pvda_znx_new(sizes[s]);
		PvdaRnx* r = pvda_rnx_new(sizes[s]);
		PvdaTnx* t = pvda_tnx_new(sizes[s]);
		PVDA_ASSERT_MSG((z) != NULL, "nn = %" PRIu64, sizes[s]);
		PVDA_ASSERT((r) != NULL);
		PVDA_ASSERT((t) != NULL);
		PVDA_ASSERT(PVDA_EQ(u64, z->nn, sizes[s]));
		PVDA_ASSERT(PVDA_EQ(u64, r->nn, sizes[s]));
		PVDA_ASSERT(PVDA_EQ(u64, t->nn, sizes[s]));
		// ZnX polynomials are 64-byte aligned for the backends, even when nn * 8 < 64
		PVDA_ASSERT(PVDA_EQ(u64, (uintptr_t)z->ptr % 64, 0));
		// The whole polynomial is writable
		for (uint64_t i = 0; i < sizes[s]; ++i)
		{
			z->ptr[i] = 0;
			r->ptr[i] = 0;
			t->ptr[i] = 0;
		}

		pvda_znx_free(z);
		pvda_rnx_free(r);
		pvda_tnx_free(t);
	}
	// Freeing NULL does nothing
	pvda_znx_free(NULL);
	pvda_rnx_free(NULL);
	pvda_tnx_free(NULL);
}

// =============================================
// |                                           |
// |                 DFT / SVP                 |
// |                                           |
// =============================================

/** @brief Naive negacyclic product in Z[X]/(X^n + 1). */
static void naive_negacyclic(int64_t* res, const int64_t* a, const int64_t* b, uint64_t n)
{
	memset(res, 0, n * sizeof(int64_t));
	for (uint64_t i = 0; i < n; ++i)
		for (uint64_t j = 0; j < n; ++j)
		{
			int64_t prod = a[i] * b[j];
			if (i + j < n)
				res[i + j] += prod;
			else
				res[i + j - n] -= prod;
		}
}

PVDA_TEST(univ_dft, round_trip_edge_values)
{
	const uint64_t nn   = 64;
	PvdaBackend* module = pvda_test_backend(nn);
	PvdaZnx* a          = pvda_znx_new(nn);
	PvdaZnx* back       = pvda_znx_new(nn);
	PvdaZnxDft* dft     = pvda_znx_dft_new(module);
	PVDA_ASSERT((dft) != NULL);

	// Zero, a single monomial, and large alternating values (the DFT is exact for |coefficients| well below 2^50)
	for (int c = 0; c < 3; ++c)
	{
		for (uint64_t i = 0; i < nn; ++i)
			a->ptr[i] =
			    c == 0 ? 0
				       : (c == 1 ? (i == nn - 1 ? -1 : 0) : ((i & 1) ? -(INT64_C(1) << 40) : (INT64_C(1) << 40) - 1));
		PVDA_ASSERT(PVDA_EQ(int, pvda_znx_coef_to_dft(module, dft, a), 0));
		PVDA_ASSERT(PVDA_EQ(int, pvda_znx_dft_to_coef(module, back, dft), 0));
		for (uint64_t i = 0; i < nn; ++i)
			PVDA_ASSERT_MSG(PVDA_EQ(i64, back->ptr[i], a->ptr[i]), "case %d coef %" PRIu64, c, i);
	}

	pvda_znx_dft_free(module, dft);
	pvda_znx_free(back);
	pvda_znx_free(a);
	pvda_backend_free(module);
}

PVDA_TEST(univ_svp_prep, prepared_product_is_negacyclic_product)
{
	const uint64_t nn   = 64;
	PvdaBackend* module = pvda_test_backend(nn);
	PvdaZnx* s          = pvda_znx_new(nn);
	int64_t a[64], got[64], expected[64];
	PvdaBivView a_biv   = {.backend = module, .nn = nn, .nb_limbs = 1, .log2_base = 4, .stride = nn, .ptr = a};
	PvdaBivView got_biv = {.backend = module, .nn = nn, .nb_limbs = 1, .log2_base = 4, .stride = nn, .ptr = got};
	PvdaZnxPrep* s_p    = pvda_znx_prep_new(module);
	PvdaBivDft* res_dft = pvdai_biv_dft_new(module, 1);
	PVDA_ASSERT((s_p) != NULL);

	PVDA_ASSERT(PVDA_EQ(int, pvda_znx_sample_ternary(pvda_test_rng(), s), 0));
	PVDA_ASSERT(PVDA_EQ(int, pvda_znx_sample_uniform_pow2(pvda_test_rng(), &(PvdaZnx){.nn = nn, .ptr = a}, 12), 0));
	PVDA_ASSERT(PVDA_EQ(int, pvda_znx_coef_to_prep(module, s_p, s), 0));
	PVDA_ASSERT(PVDA_EQ(int, pvdai_biv_svp(module, res_dft, 1, s_p, &a_biv), 0));
	PVDA_ASSERT(PVDA_EQ(int, pvdai_biv_dft_to_coef(module, &got_biv, res_dft, 1, NULL), 0));

	naive_negacyclic(expected, s->ptr, a, nn);
	for (uint64_t i = 0; i < nn; ++i) PVDA_ASSERT_MSG(PVDA_EQ(i64, got[i], expected[i]), "coef %" PRIu64, i);

	pvdai_biv_dft_free(module, res_dft);
	pvda_znx_prep_free(module, s_p);
	pvda_znx_free(s);
	pvda_backend_free(module);
}

// =============================================
// |                                           |
// |          TnX <-> RnX edge cases           |
// |                                           |
// =============================================

PVDA_TEST(tnx_rnx_encoding, rnx_edge_values)
{
	// Tiny negative values reduce to 1 - epsilon, which rounds to 1.0 in double: they must give 0, not overflow
	double rnx[6]         = {-1e-30, -0x1p-80, 1e-30, 0.5, -0.5, 0x1p-64};
	const uint64_t exp[6] = {0, 0, 0, UINT64_C(1) << 63, UINT64_C(1) << 63, 1};
	uint64_t tnx[6];
	PVDA_ASSERT(PVDA_EQ(int, pvda_rnx_to_tnx(&(PvdaTnx){.nn = 6, .ptr = tnx}, &(PvdaRnx){.nn = 6, .ptr = rnx}), 0));
	for (int i = 0; i < 6; ++i) PVDA_ASSERT_MSG(PVDA_EQ(u64, tnx[i], exp[i]), "coef %d", i);
}

PVDA_TEST(tnx_rnx_encoding, tnx_edge_values)
{
	// Read as signed numerators over 2^64: the result is in [-1/2, 1/2)
	uint64_t tnx[5]     = {0, 1, UINT64_MAX, UINT64_C(1) << 63, (UINT64_C(1) << 63) - 1};
	const double exp[5] = {0.0, 0x1p-64, -0x1p-64, -0.5, 0.5};  // 2^63 - 1 rounds to 1/2 in double
	double rnx[5];
	PVDA_ASSERT(PVDA_EQ(int, pvda_tnx_to_rnx(&(PvdaRnx){.nn = 5, .ptr = rnx}, &(PvdaTnx){.nn = 5, .ptr = tnx}), 0));
	for (int i = 0; i < 5; ++i) PVDA_ASSERT_MSG(PVDA_EQ(dbl, rnx[i], exp[i]), "coef %d", i);
}

// The three types have the same operations
#define CHECK_COPY_AND_ZERO(type, elem, new, copy, zero, free)                                       \
	do                                                                                               \
	{                                                                                                \
		type* a = new(5);                                                                            \
		type* b = new(5);                                                                            \
		type* c = new(4);                                                                            \
		PVDA_ASSERT(a && b && c);                                                                    \
		for (int i = 0; i < 5; ++i) a->ptr[i] = (elem)(i + 1);                                       \
		PVDA_ASSERT(PVDA_EQ(int, copy(b, a), PVDA_STATUS_OK));                                       \
		PVDA_ASSERT(PVDA_EQ(int, copy(b, b), PVDA_STATUS_OK));                                       \
		PVDA_ASSERT(PVDA_EQ(int, copy(c, a), PVDA_STATUS_SIZE_MISMATCH));                            \
		zero(a);                                                                                     \
		for (int i = 0; i < 5; ++i) PVDA_ASSERT(a->ptr[i] == (elem)0 && b->ptr[i] == (elem)(i + 1)); \
		for (int i = 0; i < 4; ++i) PVDA_ASSERT(c->ptr[i] == (elem)0);                               \
		free(c);                                                                                     \
		free(b);                                                                                     \
		free(a);                                                                                     \
	} while (0)

PVDA_TEST(univ_ops, copy_and_zero)
{
	CHECK_COPY_AND_ZERO(PvdaZnx, int64_t, pvda_znx_new, pvda_znx_copy, pvda_znx_zero, pvda_znx_free);
	CHECK_COPY_AND_ZERO(PvdaTnx, uint64_t, pvda_tnx_new, pvda_tnx_copy, pvda_tnx_zero, pvda_tnx_free);
	CHECK_COPY_AND_ZERO(PvdaRnx, double, pvda_rnx_new, pvda_rnx_copy, pvda_rnx_zero, pvda_rnx_free);
}
