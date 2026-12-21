#include <float.h>
#include <inttypes.h>
#include <stdint.h>

#include "adapter/backend_internal.h"
#include "heint.h"
#include "pvda/adapter/backend.h"
#include "pvda/glwe/params.h"
#include "pvda/poly/biv.h"
#include "pvda/poly/sample.h"
#include "pvda/poly/univ.h"
#include "pvda_test.h"
#include "test_utils.h"

PVDA_TEST(heint_enc, sanity1)
{
	uint64_t nn                       = 8;
	PvdaBackend* module               = pvda_test_backend(nn);
	PvdaGlweParams params_glwe_val    = pvda_test_glwe_params(nn, 1, 19, 4);
	const PvdaGlweParams* params_glwe = &params_glwe_val;
	uint64_t t                        = 17;  // 2*nn + 1

	PvdaTnx* in_tnx  = pvda_tnx_new(params_glwe->nn);
	PvdaBiv* biv_out = pvda_biv_new(module, params_glwe->nb_limbs_mask, params_glwe->log2_base);

	pvda_znx_sample_uniform(pvda_test_rng(module), &(PvdaZnx){.nn = in_tnx->nn, .ptr = (int64_t*)in_tnx->ptr}, 0,
	                        t - 1);

	int st = heint_encode(module, params_glwe, &biv_out->v, nn, t, in_tnx->ptr);

	PVDA_ASSERT(PVDA_EQ(i32, st, 0));
	pvda_tnx_free(in_tnx);
	pvda_biv_free(biv_out);
	pvda_backend_free(module);
}

PVDA_TEST(heint_enc, backforth)
{
	uint64_t nn                       = 8;
	PvdaBackend* module               = pvda_test_backend(nn);
	PvdaGlweParams params_glwe_val    = pvda_test_glwe_params(nn, 1, 19, 6);
	const PvdaGlweParams* params_glwe = &params_glwe_val;
	uint64_t t                        = 17;  // 2*nn + 1

	PvdaTnx* in_tnx  = pvda_tnx_new(params_glwe->nn);
	PvdaTnx* out_tnx = pvda_tnx_new(params_glwe->nn);
	PvdaBiv* biv_out = pvda_biv_new(module, params_glwe->nb_limbs_mask, params_glwe->log2_base);

	pvda_znx_sample_uniform(pvda_test_rng(module), &(PvdaZnx){.nn = in_tnx->nn, .ptr = (int64_t*)in_tnx->ptr}, 0,
	                        t - 1);

	int st  = heint_encode(module, params_glwe, &biv_out->v, nn, t, in_tnx->ptr);
	int st2 = heint_decode(module, params_glwe, out_tnx->ptr, nn, t, &biv_out->v);

	PVDA_ASSERT(PVDA_EQ(i32, st, 0));
	PVDA_ASSERT(PVDA_EQ(i32, st2, 0));

	for (uint64_t i = 0; i < nn; ++i)
	{
		PVDA_ASSERT(PVDA_EQ(i64, in_tnx->ptr[i], out_tnx->ptr[i]));
	}

	pvda_tnx_free(in_tnx);
	pvda_tnx_free(out_tnx);
	pvda_biv_free(biv_out);
	pvda_backend_free(module);
}
PVDA_TEST(heint_enc, backforth3)
{
	uint64_t nn                       = 1024;
	PvdaBackend* module               = pvda_test_backend(nn);
	PvdaGlweParams params_glwe_val    = pvda_test_glwe_params(nn, 1, 19, 6);
	const PvdaGlweParams* params_glwe = &params_glwe_val;
	uint64_t t                        = 4085761;

	PvdaTnx* in_tnx  = pvda_tnx_new(params_glwe->nn);
	PvdaTnx* out_tnx = pvda_tnx_new(params_glwe->nn);
	PvdaBiv* biv_out = pvda_biv_new(module, params_glwe->nb_limbs_mask, params_glwe->log2_base);

	pvda_znx_sample_uniform(pvda_test_rng(module), &(PvdaZnx){.nn = in_tnx->nn, .ptr = (int64_t*)in_tnx->ptr}, 0,
	                        t - 1);

	int st  = heint_encode(module, params_glwe, &biv_out->v, nn, t, in_tnx->ptr);
	int st2 = heint_decode(module, params_glwe, out_tnx->ptr, nn, t, &biv_out->v);

	PVDA_ASSERT(PVDA_EQ(i32, st, 0));
	PVDA_ASSERT(PVDA_EQ(i32, st2, 0));

	for (uint64_t i = 0; i < nn; ++i)
	{
		PVDA_ASSERT(PVDA_EQ(i64, in_tnx->ptr[i], out_tnx->ptr[i]));
	}

	pvda_tnx_free(in_tnx);
	pvda_tnx_free(out_tnx);
	pvda_biv_free(biv_out);
	pvda_backend_free(module);
}

PVDA_TEST(heint_enc, backforth2)
{
	uint64_t nn                       = 1024;
	PvdaBackend* module               = pvda_test_backend(nn);
	PvdaGlweParams params_glwe_val    = pvda_test_glwe_params(nn, 1, 19, 6);
	const PvdaGlweParams* params_glwe = &params_glwe_val;
	uint64_t t                        = 12289;  // 6*2*nn + 1

	PvdaTnx* in_tnx  = pvda_tnx_new(params_glwe->nn);
	PvdaTnx* out_tnx = pvda_tnx_new(params_glwe->nn);
	PvdaBiv* biv_out = pvda_biv_new(module, params_glwe->nb_limbs_mask, params_glwe->log2_base);

	pvda_znx_sample_uniform(pvda_test_rng(module), &(PvdaZnx){.nn = in_tnx->nn, .ptr = (int64_t*)in_tnx->ptr}, 0,
	                        t - 1);

	int st  = heint_encode(module, params_glwe, &biv_out->v, nn, t, in_tnx->ptr);
	int st2 = heint_decode(module, params_glwe, out_tnx->ptr, nn, t, &biv_out->v);

	PVDA_ASSERT(PVDA_EQ(i32, st, 0));
	PVDA_ASSERT(PVDA_EQ(i32, st2, 0));

	for (uint64_t i = 0; i < nn; ++i)
	{
		PVDA_ASSERT(PVDA_EQ(i64, in_tnx->ptr[i], out_tnx->ptr[i]));
	}

	pvda_tnx_free(in_tnx);
	pvda_tnx_free(out_tnx);
	pvda_biv_free(biv_out);
	pvda_backend_free(module);
}

// heint.h allows any prime t <= 2^31 with t = 1 mod 2N. With N = 1024 and t close to 2^31, the NTT sums
// (N terms in [0, t)) exceed 2^32, so this checks that they are reduced mod t and not mod 2^32.
#define HEINT_LARGE_T 2147473409ull  // Largest prime < 2^31 with t = 1 mod 2048

PVDA_TEST(heint_enc, backforth_large_t)
{
	uint64_t nn                       = 1024;
	PvdaBackend* module               = pvda_test_backend(nn);
	PvdaGlweParams params_glwe_val    = pvda_test_glwe_params(nn, 1, 19, 6);
	const PvdaGlweParams* params_glwe = &params_glwe_val;
	uint64_t t                        = HEINT_LARGE_T;

	PvdaTnx* in_tnx  = pvda_tnx_new(params_glwe->nn);
	PvdaTnx* out_tnx = pvda_tnx_new(params_glwe->nn);
	PvdaBiv* biv_out = pvda_biv_new(module, params_glwe->nb_limbs_mask, params_glwe->log2_base);

	pvda_znx_sample_uniform(pvda_test_rng(module), &(PvdaZnx){.nn = in_tnx->nn, .ptr = (int64_t*)in_tnx->ptr}, 0,
	                        t - 1);

	int st  = heint_encode(module, params_glwe, &biv_out->v, nn, t, in_tnx->ptr);
	int st2 = heint_decode(module, params_glwe, out_tnx->ptr, nn, t, &biv_out->v);

	PVDA_ASSERT(PVDA_EQ(i32, st, 0));
	PVDA_ASSERT(PVDA_EQ(i32, st2, 0));

	for (uint64_t i = 0; i < nn; ++i)
	{
		PVDA_ASSERT_MSG(PVDA_EQ(u64, in_tnx->ptr[i], out_tnx->ptr[i]), "slot %" PRIu64, i);
	}

	pvda_tnx_free(in_tnx);
	pvda_tnx_free(out_tnx);
	pvda_biv_free(biv_out);
	pvda_backend_free(module);
}

PVDA_TEST(heint_internals, backforth_large_t)
{
	uint64_t nn                       = 1024;
	PvdaBackend* module               = pvda_test_backend(nn);
	PvdaGlweParams params_glwe_val    = pvda_test_glwe_params(nn, 1, 19, 6);
	const PvdaGlweParams* params_glwe = &params_glwe_val;
	uint64_t t                        = HEINT_LARGE_T;

	PvdaTnx* in_tnx  = pvda_tnx_new(params_glwe->nn);
	PvdaTnx* mid_tnx = pvda_tnx_new(params_glwe->nn);
	PvdaTnx* out_tnx = pvda_tnx_new(params_glwe->nn);

	pvda_znx_sample_uniform(pvda_test_rng(module), &(PvdaZnx){.nn = in_tnx->nn, .ptr = (int64_t*)in_tnx->ptr}, 0,
	                        t - 1);

	int st  = internal_slow_intt_heint(module, mid_tnx->ptr, in_tnx->ptr, t);
	int st2 = internal_slow_ntt_heint(module, out_tnx->ptr, mid_tnx->ptr, t);
	PVDA_ASSERT(PVDA_EQ(i32, st, 0));
	PVDA_ASSERT(PVDA_EQ(i32, st2, 0));

	for (uint64_t i = 0; i < nn; ++i)
	{
		PVDA_ASSERT_MSG(PVDA_LT(u64, mid_tnx->ptr[i], t), "intt output %" PRIu64 " not reduced mod t", i);
		PVDA_ASSERT_MSG(PVDA_EQ(u64, in_tnx->ptr[i], out_tnx->ptr[i]), "slot %" PRIu64, i);
	}

	pvda_tnx_free(in_tnx);
	pvda_tnx_free(out_tnx);
	pvda_tnx_free(mid_tnx);
	pvda_backend_free(module);
}

PVDA_TEST(heint_internals, sanity1)
{
	uint64_t nn                       = 8;
	PvdaBackend* module               = pvda_test_backend(nn);
	PvdaGlweParams params_glwe_val    = pvda_test_glwe_params(nn, 1, 19, 4);
	const PvdaGlweParams* params_glwe = &params_glwe_val;
	uint64_t t                        = 17;  // 2*nn + 1

	PvdaTnx* in_tnx  = pvda_tnx_new(params_glwe->nn);
	PvdaTnx* out_tnx = pvda_tnx_new(params_glwe->nn);

	pvda_znx_sample_uniform(pvda_test_rng(module), &(PvdaZnx){.nn = in_tnx->nn, .ptr = (int64_t*)in_tnx->ptr}, 0,
	                        t - 1);

	int st = internal_slow_intt_heint(module, out_tnx->ptr, in_tnx->ptr, t);

	PVDA_ASSERT(PVDA_EQ(i32, st, 0));
	pvda_tnx_free(in_tnx);
	pvda_tnx_free(out_tnx);
	pvda_backend_free(module);
}

PVDA_TEST(heint_internals, sanity2)
{
	uint64_t nn                       = 8;
	PvdaBackend* module               = pvda_test_backend(nn);
	PvdaGlweParams params_glwe_val    = pvda_test_glwe_params(nn, 1, 19, 4);
	const PvdaGlweParams* params_glwe = &params_glwe_val;
	uint64_t t                        = 17;  // 2*nn + 1

	PvdaTnx* in_tnx  = pvda_tnx_new(params_glwe->nn);
	PvdaTnx* out_tnx = pvda_tnx_new(params_glwe->nn);

	pvda_znx_sample_uniform(pvda_test_rng(module), &(PvdaZnx){.nn = in_tnx->nn, .ptr = (int64_t*)in_tnx->ptr}, 0,
	                        t - 1);

	int st = internal_slow_ntt_heint(module, out_tnx->ptr, in_tnx->ptr, t);

	PVDA_ASSERT(PVDA_EQ(i32, st, 0));
	pvda_tnx_free(in_tnx);
	pvda_tnx_free(out_tnx);
	pvda_backend_free(module);
}

PVDA_TEST(heint_internals, backforth)
{
	uint64_t nn                       = 8;
	PvdaBackend* module               = pvda_test_backend(nn);
	PvdaGlweParams params_glwe_val    = pvda_test_glwe_params(nn, 1, 19, 4);
	const PvdaGlweParams* params_glwe = &params_glwe_val;
	uint64_t t                        = 17;  // 2*nn + 1

	PvdaTnx* in_tnx  = pvda_tnx_new(params_glwe->nn);
	PvdaTnx* mid_tnx = pvda_tnx_new(params_glwe->nn);
	PvdaTnx* out_tnx = pvda_tnx_new(params_glwe->nn);

	pvda_znx_sample_uniform(pvda_test_rng(module), &(PvdaZnx){.nn = in_tnx->nn, .ptr = (int64_t*)in_tnx->ptr}, 0,
	                        t - 1);

	int st  = internal_slow_intt_heint(module, mid_tnx->ptr, in_tnx->ptr, t);
	int st2 = internal_slow_ntt_heint(module, out_tnx->ptr, mid_tnx->ptr, t);
	PVDA_ASSERT(PVDA_EQ(i32, st, 0));
	PVDA_ASSERT(PVDA_EQ(i32, st2, 0));

	for (uint64_t i = 0; i < nn; ++i)
	{
		PVDA_ASSERT(PVDA_EQ(i64, in_tnx->ptr[i], out_tnx->ptr[i]));
	}

	pvda_tnx_free(in_tnx);
	pvda_tnx_free(out_tnx);
	pvda_tnx_free(mid_tnx);
	pvda_backend_free(module);
}

// =============================================
// |                                           |
// |                Edge cases                 |
// |                                           |
// =============================================

#include "common/log_internal.h"

PVDA_TEST(heint_edge, boundary_slot_values_round_trip)
{
	uint64_t nn                       = 8;
	PvdaBackend* module               = pvda_test_backend(nn);
	PvdaGlweParams params_glwe_val    = pvda_test_glwe_params(nn, 1, 19, 6);
	const PvdaGlweParams* params_glwe = &params_glwe_val;
	uint64_t t                        = 17;
	uint64_t in[8]                    = {0, 1, t - 1, t - 1, 0, 0, 8, 9};
	uint64_t out[8];
	PvdaBiv* biv = pvda_biv_new(module, params_glwe->nb_limbs_mask, params_glwe->log2_base);

	PVDA_ASSERT(PVDA_EQ(i32, heint_encode(module, params_glwe, &biv->v, nn, t, in), 0));
	PVDA_ASSERT(PVDA_EQ(i32, heint_decode(module, params_glwe, out, nn, t, &biv->v), 0));
	for (int i = 0; i < 8; ++i) PVDA_ASSERT_MSG(PVDA_EQ(u64, out[i], in[i]), "slot %d", i);

	// All zeros encode to the zero polynomial
	uint64_t zeros[8] = {0};
	PVDA_ASSERT(PVDA_EQ(i32, heint_encode(module, params_glwe, &biv->v, nn, t, zeros), 0));
	for (uint64_t i = 0; i < biv->v.nb_limbs * nn; ++i) PVDA_ASSERT(PVDA_EQ(i64, biv->v.ptr[i], 0));

	pvda_biv_free(biv);
	pvda_backend_free(module);
}

PVDA_TEST(heint_edge, rejects_unsupported_slots_and_modulus)
{
	uint64_t nn                       = 8;
	PvdaBackend* module               = pvda_test_backend(nn);
	PvdaGlweParams params_glwe_val    = pvda_test_glwe_params(nn, 1, 19, 6);
	const PvdaGlweParams* params_glwe = &params_glwe_val;
	uint64_t in[8]                    = {1, 2, 3, 4, 5, 6, 7, 8};
	uint64_t out[8];
	PvdaBiv* biv = pvda_biv_new(module, params_glwe->nb_limbs_mask, params_glwe->log2_base);

	// No primitive 2N-th root of unity modulo 19
	PVDA_ASSERT(PVDA_EQ(i32, heint_encode(module, params_glwe, &biv->v, nn, 19, in), -1));

	// Only n_slots = N is supported
	PVDA_ASSERT(PVDA_EQ(i32, heint_encode(module, params_glwe, &biv->v, nn / 2, 17, in), -1));
	PVDA_ASSERT(PVDA_EQ(i32, heint_decode(module, params_glwe, out, nn / 2, 17, &biv->v), -1));

	pvda_biv_free(biv);
	pvda_backend_free(module);
}
