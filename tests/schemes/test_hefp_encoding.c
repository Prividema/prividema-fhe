#include <float.h>
#include <inttypes.h>
#include <stdint.h>
#include <stdlib.h>

#include "adapter/backend_internal.h"
#include "hefp.h"
#include "hefp_private.h"
#include "pvda/glwe/params.h"
#include "pvda/poly/biv.h"
#include "pvda/poly/sample.h"
#include "pvda/poly/univ.h"
#include "pvda_test.h"
#include "test_utils.h"

PVDA_TEST_P(hefp_internal_1, back_and_forth, PvdaTstParams, default_params_fn)
{
	INIT_PVDA_PARAMS_GGSW(param);
	PvdaRnx* initial_vec = pvda_rnx_new(params_glwe->nn);
	PvdaRnx* final_vec   = pvda_rnx_new(params_glwe->nn);
	PvdaRnx* interm_vec  = pvda_rnx_new(params_glwe->nn);

	uint64_t nn = params_glwe->nn;

	rnx_random_vec(module, initial_vec, params_glwe);

	hefp_encode_slow_internal(interm_vec->ptr, nn, (PvdaComplex*)initial_vec->ptr);
	hefp_decode_slow_internal((PvdaComplex*)final_vec->ptr, nn, interm_vec->ptr);

	pvda_assert_polynomial_distance(params_glwe, initial_vec, final_vec, 0.0001, 0.0001);

	pvda_rnx_free(initial_vec);
	pvda_rnx_free(final_vec);
	pvda_rnx_free(interm_vec);
	DELETE_PVDA_PARAMS_GGSW;
}

PVDA_TEST_P(hefp_fft, forth_and_back_slow, PvdaTstParams, default_params_fn)
{
	INIT_PVDA_PARAMS_GGSW(param);
	PvdaRnx* initial_vec = pvda_rnx_new(params_glwe->nn);
	PvdaRnx* final_vec   = pvda_rnx_new(params_glwe->nn);
	PvdaRnx* interm_vec  = pvda_rnx_new(params_glwe->nn);

	uint64_t nn = params_glwe->nn;

	rnx_random_vec(module, initial_vec, params_glwe);

	hefp_encode_internal(module, interm_vec->ptr, nn / 2, (PvdaComplex*)initial_vec->ptr, 0);
	hefp_decode_slow_internal((PvdaComplex*)final_vec->ptr, nn, interm_vec->ptr);

	pvda_assert_polynomial_distance(params_glwe, initial_vec, final_vec, 0.0001, 0.0001);

	pvda_rnx_free(initial_vec);
	pvda_rnx_free(final_vec);
	pvda_rnx_free(interm_vec);
	DELETE_PVDA_PARAMS_GGSW;
}

PVDA_TEST_P(hefp_fft, forth_slow_and_back, PvdaTstParams, default_params_fn)
{
	INIT_PVDA_PARAMS_GGSW(param);
	PvdaRnx* initial_vec = pvda_rnx_new(params_glwe->nn);
	PvdaRnx* final_vec   = pvda_rnx_new(params_glwe->nn);
	PvdaRnx* interm_vec  = pvda_rnx_new(params_glwe->nn);

	uint64_t nn = params_glwe->nn;

	rnx_random_vec(module, initial_vec, params_glwe);

	hefp_encode_slow_internal(interm_vec->ptr, nn, (PvdaComplex*)initial_vec->ptr);
	hefp_decode_internal(module, (PvdaComplex*)final_vec->ptr, nn / 2, interm_vec->ptr);

	pvda_assert_polynomial_distance(params_glwe, initial_vec, final_vec, 0.0001, 0.0001);

	pvda_rnx_free(initial_vec);
	pvda_rnx_free(final_vec);
	pvda_rnx_free(interm_vec);
	DELETE_PVDA_PARAMS_GGSW;
}

PVDA_TEST_P(hefp_fft, forth_and_back, PvdaTstParams, default_params_fn)
{
	INIT_PVDA_PARAMS_GGSW(param);
	PvdaRnx* initial_vec = pvda_rnx_new(params_glwe->nn);
	PvdaRnx* final_vec   = pvda_rnx_new(params_glwe->nn);
	PvdaRnx* interm_vec  = pvda_rnx_new(params_glwe->nn);

	uint64_t nn = params_glwe->nn;

	rnx_random_vec(module, initial_vec, params_glwe);

	hefp_encode_internal(module, interm_vec->ptr, nn / 2, (PvdaComplex*)initial_vec->ptr, 0);
	hefp_decode_internal(module, (PvdaComplex*)final_vec->ptr, nn / 2, interm_vec->ptr);

	pvda_assert_polynomial_distance(params_glwe, initial_vec, final_vec, 0.0001, 0.0001);

	pvda_rnx_free(initial_vec);
	pvda_rnx_free(final_vec);
	pvda_rnx_free(interm_vec);
	DELETE_PVDA_PARAMS_GGSW;
}

PVDA_TEST_P(hefp_encoding, forth_and_back, PvdaTstParams, default_params_fn)
{
	INIT_PVDA_PARAMS_GGSW(param);
	PvdaRnx* initial_vec = pvda_rnx_new(params_glwe->nn);
	PvdaRnx* final_vec   = pvda_rnx_new(params_glwe->nn);
	PvdaBiv* interm_vec  = pvda_biv_new(module, params_glwe->nb_limbs_mask, params_glwe->log2_base);
	PvdaTnx* tmp_tnx     = pvda_tnx_new(params_glwe->nn);

	uint64_t nn = params_glwe->nn;

	// (ab)use the fact that tnx and Z mod 2^64 are isomorphic and
	// the memory representation is the same for isomorphic values
	// We need to limit the bits to less than 64 due to the shift we will do
	pvda_znx_sample_uniform_pow2(pvda_test_rng(module), &(PvdaZnx){.nn = tmp_tnx->nn, .ptr = (int64_t*)tmp_tnx->ptr},
	                             52);

	// Test for different scaling values
	for (int i = -9; i <= 0; ++i)
	{
		pvda_tnx_to_rnx(initial_vec, tmp_tnx);

		hefp_encode(module, params_glwe, &interm_vec->v, nn / 2, i, (PvdaComplex*)initial_vec->ptr);
		hefp_decode(module, params_glwe, (PvdaComplex*)final_vec->ptr, nn / 2, i, &interm_vec->v);

		// Compare the two vectors
		pvda_assert_polynomial_distance(params_glwe, initial_vec, final_vec, 0.0001, 0.0001);
	}

	pvda_rnx_free(initial_vec);
	pvda_rnx_free(final_vec);
	pvda_biv_free(interm_vec);
	pvda_tnx_free(tmp_tnx);

	DELETE_PVDA_PARAMS_GGSW;
}

PVDA_TEST_P(hefp_encoding, forth_and_back_not_all_slots, PvdaTstParams, default_params_fn)
{
	INIT_PVDA_PARAMS_GGSW(param);
	PvdaRnx* initial_vec = pvda_rnx_new(params_glwe->nn);
	PvdaRnx* final_vec   = pvda_rnx_new(params_glwe->nn);
	PvdaBiv* interm_vec  = pvda_biv_new(module, params_glwe->nb_limbs_mask, params_glwe->log2_base);
	PvdaTnx* tmp_tnx     = pvda_tnx_new(params_glwe->nn);

	uint64_t nn = params_glwe->nn;

	// (ab)use the fact that tnx and Z mod 2^64 are isomorphic and
	// the memory representation is the same for isomorphic values
	// We need to limit the bits to less than 64 due to the shift we will do
	pvda_znx_sample_uniform_pow2(pvda_test_rng(module), &(PvdaZnx){.nn = tmp_tnx->nn, .ptr = (int64_t*)tmp_tnx->ptr},
	                             52);

	// Test for different number of slots, from 2 to nn/2
	for (uint64_t i = 2; i < nn; i *= 2)
	{
		pvda_tnx_to_rnx(initial_vec, tmp_tnx);

		hefp_encode(module, params_glwe, &interm_vec->v, i, 0, (PvdaComplex*)initial_vec->ptr);
		hefp_decode(module, params_glwe, (PvdaComplex*)final_vec->ptr, i, 0, &interm_vec->v);

		// Create a new params object so that we only compare the first "i*2" coefficients,
		// which is actually the first i complex slots
		PvdaGlweParams compar_params = *params_glwe;
		compar_params.nn             = i * 2;
		pvda_assert_polynomial_distance(&compar_params, initial_vec, final_vec, 0.0001, 0.0001);
	}

	pvda_rnx_free(initial_vec);
	pvda_rnx_free(final_vec);
	pvda_biv_free(interm_vec);
	pvda_tnx_free(tmp_tnx);

	DELETE_PVDA_PARAMS_GGSW;
}

// =============================================
// |                                           |
// |              hefp_decode_fft              |
// |                                           |
// =============================================

#include <math.h>

#include "common/complex_internal.h"
#include "common/math_internal.h"

/** @brief Runs hefp_decode_fft on the coefficients in (packed as re = in[i], im = in[i + N/2]) for ring size nn. */
static void decode_fft_vs_slow(uint64_t nn, const double* in)
{
	PvdaBackend* module = pvda_test_backend(nn);
	uint64_t slots      = nn / 2;
	PvdaComplex* fast   = malloc(slots * sizeof(PvdaComplex));
	PvdaComplex* slow   = malloc(slots * sizeof(PvdaComplex));
	for (uint64_t i = 0; i < slots; ++i) fast[i] = (PvdaComplex){in[i], in[i + slots]};

	PVDA_ASSERT(PVDA_EQ(int, hefp_decode_fft(module, fast, slots), 0));
	hefp_decode_slow_internal(slow, nn, (double*)in);
	for (uint64_t j = 0; j < slots; ++j)
		PVDA_ASSERT_MSG(pvdai_complex_get_abs(pvdai_complex_sub(fast[j], slow[j])) < 1e-9 * (double)nn,
		                "nn %" PRIu64 " slot %" PRIu64 ": %g%+gi vs %g%+gi", nn, j, fast[j].re, fast[j].im, slow[j].re,
		                slow[j].im);

	free(slow);
	free(fast);
	pvda_backend_free(module);
}

PVDA_TEST(hefp_decode_fft, matches_slow_decoding)
{
	static const uint64_t sizes[] = {4, 8, 64, 1024};  // 4: the smallest case, slots = 2
	for (size_t s = 0; s < sizeof(sizes) / sizeof(sizes[0]); ++s)
	{
		uint64_t nn = sizes[s];
		double* in  = malloc(nn * sizeof(double));
		for (uint64_t i = 0; i < nn; ++i) in[i] = sin(1.0 + 3.7 * (double)i) * 0.5;
		decode_fft_vs_slow(nn, in);
		free(in);
	}
}

PVDA_TEST(hefp_decode_fft, known_polynomials)
{
	const uint64_t nn = 16, slots = nn / 2;
	PvdaBackend* module = pvda_test_backend(nn);
	PvdaComplex v[8];

	// The constant polynomial 1 evaluates to 1 in every slot
	for (uint64_t i = 0; i < slots; ++i) v[i] = (PvdaComplex){i == 0 ? 1 : 0, 0};
	PVDA_ASSERT(PVDA_EQ(int, hefp_decode_fft(module, v, slots), 0));
	for (uint64_t j = 0; j < slots; ++j)
		PVDA_ASSERT_MSG(pvdai_complex_get_abs(pvdai_complex_sub(v[j], (PvdaComplex){1, 0})) < 1e-12, "slot %" PRIu64,
		                j);

	// The zero polynomial gives 0
	for (uint64_t i = 0; i < slots; ++i) v[i] = (PvdaComplex){0, 0};
	PVDA_ASSERT(PVDA_EQ(int, hefp_decode_fft(module, v, slots), 0));
	for (uint64_t j = 0; j < slots; ++j) PVDA_ASSERT(PVDA_EQ(dbl, pvdai_complex_get_abs(v[j]), 0.0));

	// X evaluates to the primitive 2N-th roots exp(i pi 5^j / N), one per slot
	for (uint64_t i = 0; i < slots; ++i) v[i] = (PvdaComplex){i == 1 ? 1 : 0, 0};
	PVDA_ASSERT(PVDA_EQ(int, hefp_decode_fft(module, v, slots), 0));
	uint64_t pw = 1;
	for (uint64_t j = 0; j < slots; ++j)
	{
		PvdaComplex root = pvdai_complex_get_unit(PVDA_PI * (double)pw / (double)nn);
		PVDA_ASSERT_MSG(pvdai_complex_get_abs(pvdai_complex_sub(v[j], root)) < 1e-12, "slot %" PRIu64, j);
		pw = (pw * 5) % (2 * nn);
	}

	pvda_backend_free(module);
}
