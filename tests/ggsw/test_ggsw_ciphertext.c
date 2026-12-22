#include <inttypes.h>
#include <stdint.h>
#include <string.h>

#include "adapter/backend_internal.h"
#include "pvda/common/status.h"
#include "pvda/ggsw/ggsw.h"
#include "pvda/ggsw/params.h"
#include "pvda/glwe/glwe.h"
#include "pvda/glwe/params.h"
#include "pvda/poly/biv.h"
#include "pvda/poly/sample.h"
#include "pvda/poly/univ.h"
#include "pvda_test.h"
#include "test_utils.h"

/** @brief Fills every row of a with uniform limbs of nb_bits bits. */
static void sample_rows(const PvdaBackend* module, PvdaGgsw* a, uint64_t nb_bits)
{
	const PvdaGlweParams* in = &a->params.in;
	for (uint64_t r = 0; r < in->nb_limbs; ++r)
	{
		PvdaGlweView row = pvda_ggsw_get_row(a, r % (in->k + 1), r / (in->k + 1));
		PvdaBivView flat = pvda_glwe_get_biv(&row);
		PVDA_ASSERT(pvda_biv_sample_uniform_pow2(module, pvda_test_rng(), &flat, nb_bits) == 0);
	}
}

PVDA_TEST_P(ggsw_ciphertext, new_is_zero_and_rows_tile_memory, PvdaTstParams, default_params_fn)
{
	INIT_PVDA_PARAMS_GGSW(param);
	PvdaGgsw* ggsw = pvda_ggsw_new(module, params_ggsw);
	PVDA_ASSERT(ggsw != NULL);
	PVDA_ASSERT(ggsw->backend == module);
	PVDA_ASSERT(pvda_ggsw_params_is_equal(&ggsw->params, params_ggsw));

	const PvdaGlweParams* in = &params_ggsw->in;
	uint64_t row_coefs       = params_glwe->nb_limbs * params_glwe->nn;
	const int64_t* coefs     = pvda_test_ggsw_coefs(ggsw);
	for (uint64_t c = 0; c < in->nb_limbs * row_coefs; ++c) PVDA_ASSERT(PVDA_EQ(i64, coefs[c], 0));
	for (uint64_t r = 0; r < in->nb_limbs; ++r)
	{
		uint64_t j       = r % (in->k + 1);
		uint64_t i       = r / (in->k + 1);
		PvdaGlweView row = pvda_ggsw_get_row(ggsw, j, i);
		PVDA_ASSERT_MSG(row.ptr == ggsw->ptr + r * row_coefs, "row (%" PRIu64 ", %" PRIu64 ")", j, i);
		PVDA_ASSERT(row.backend == module);
		PVDA_ASSERT(pvda_glwe_params_is_equal(&row.params, params_glwe));
	}
	PVDA_ASSERT(pvda_ggsw_get_row(ggsw, in->k + 1, 0).ptr == NULL);
	PVDA_ASSERT(pvda_ggsw_get_row(ggsw, 0, in->nb_limbs).ptr == NULL);
	PVDA_ASSERT(pvda_ggsw_get_row(ggsw, in->k, (in->nb_limbs - 1) / (in->k + 1) + 1).ptr == NULL);

	pvda_ggsw_free(ggsw);
	pvda_ggsw_free(NULL);
	DELETE_PVDA_PARAMS_GGSW;
}

PVDA_TEST_P(ggsw_ciphertext, normalize_matches_rows, PvdaTstParams, default_params_fn)
{
	INIT_PVDA_PARAMS_GGSW(param);
	PvdaGgsw* ggsw = pvda_ggsw_new(module, params_ggsw);
	PvdaGgsw* res  = pvda_ggsw_new(module, params_ggsw);
	PvdaGlwe* glwe = pvda_glwe_new(module, params_glwe);
	sample_rows(module, ggsw, params_glwe->log2_base + 4);
	PVDA_ASSERT(PVDA_EQ(int, pvda_ggsw_normalize(module, res, ggsw), 0));

	const PvdaGlweParams* in = &params_ggsw->in;
	for (uint64_t r = 0; r < in->nb_limbs; ++r)
	{
		PvdaGlweView src = pvda_ggsw_get_row(ggsw, r % (in->k + 1), r / (in->k + 1));
		PvdaGlweView got = pvda_ggsw_get_row(res, r % (in->k + 1), r / (in->k + 1));
		PVDA_ASSERT(pvda_glwe_normalize(module, &glwe->v, &src) == 0);
		PVDA_ASSERT_MSG(pvda_test_glwe_is_equal(&got, &glwe->v), "row %" PRIu64, r);
	}
	// In place
	PVDA_ASSERT(PVDA_EQ(int, pvda_ggsw_normalize(module, ggsw, ggsw), 0));
	const int64_t* ggsw_coefs = pvda_test_ggsw_coefs(ggsw);
	const int64_t* res_coefs  = pvda_test_ggsw_coefs(res);
	for (uint64_t c = 0; c < in->nb_limbs * params_glwe->nb_limbs * params_glwe->nn; ++c)
		PVDA_ASSERT(PVDA_EQ(i64, ggsw_coefs[c], res_coefs[c]));

	pvda_glwe_free(glwe);
	pvda_ggsw_free(ggsw);
	pvda_ggsw_free(res);
	DELETE_PVDA_PARAMS_GGSW;
}

PVDA_TEST_P(ggsw_ciphertext, add, PvdaTstParams, default_params_fn)
{
	INIT_PVDA_PARAMS_GGSW(param);
	PvdaGgsw* lhs = pvda_ggsw_new(module, params_ggsw);
	PvdaGgsw* rhs = pvda_ggsw_new(module, params_ggsw);
	PvdaGgsw* sum = pvda_ggsw_new(module, params_ggsw);
	sample_rows(module, lhs, params_glwe->log2_base - 1);
	sample_rows(module, rhs, params_glwe->log2_base - 1);

	PVDA_ASSERT(PVDA_EQ(int, pvda_ggsw_add(module, sum, lhs, rhs), 0));
	uint64_t total           = params_ggsw->in.nb_limbs * params_glwe->nb_limbs * params_glwe->nn;
	const int64_t* sum_coefs = pvda_test_ggsw_coefs(sum);
	const int64_t* lhs_coefs = pvda_test_ggsw_coefs(lhs);
	const int64_t* rhs_coefs = pvda_test_ggsw_coefs(rhs);
	for (uint64_t idx = 0; idx < total; ++idx)
		PVDA_ASSERT_MSG(PVDA_EQ(i64, sum_coefs[idx], lhs_coefs[idx] + rhs_coefs[idx]), "index %" PRIu64, idx);
	// Output aliased to an input
	PVDA_ASSERT(PVDA_EQ(int, pvda_ggsw_add(module, lhs, lhs, rhs), 0));
	lhs_coefs = pvda_test_ggsw_coefs(lhs);
	for (uint64_t idx = 0; idx < total; ++idx) PVDA_ASSERT(PVDA_EQ(i64, lhs_coefs[idx], sum_coefs[idx]));

	pvda_ggsw_free(lhs);
	pvda_ggsw_free(rhs);
	pvda_ggsw_free(sum);
	DELETE_PVDA_PARAMS_GGSW;
}

PVDA_TEST_P(ggsw_ciphertext, mul_poly, PvdaTstParams, default_params_fn)
{
	INIT_PVDA_PARAMS_GGSW(param);
	PvdaZnx* u          = pvda_znx_new(params_glwe->nn);
	PvdaZnxPrep* u_prep = pvda_znx_prep_new(module);
	PvdaGgsw* ggsw      = pvda_ggsw_new(module, params_ggsw);
	PvdaGgsw* product   = pvda_ggsw_new(module, params_ggsw);
	PvdaZnx* expected   = pvda_znx_new(params_glwe->nn);

	PVDA_ASSERT(pvda_znx_sample_uniform_pow2(pvda_test_rng(), u, params_glwe->log2_base - 1) == 0);
	sample_rows(module, ggsw, params_glwe->log2_base - 1);
	PVDA_ASSERT(pvda_znx_coef_to_prep(module, u_prep, u) == 0);
	PVDA_ASSERT(PVDA_EQ(int, pvda_ggsw_mul_poly(module, product, ggsw, u_prep), 0));

	uint64_t nn                  = params_glwe->nn;
	uint64_t total               = params_ggsw->in.nb_limbs * params_glwe->nb_limbs;
	const int64_t* in_coefs      = pvda_test_ggsw_coefs(ggsw);
	const int64_t* product_coefs = pvda_test_ggsw_coefs(product);
	PvdaZnx* in_poly             = pvda_znx_new(nn);
	for (uint64_t limb = 0; limb < total; ++limb)
	{
		memcpy(in_poly->ptr, in_coefs + limb * nn, nn * sizeof(int64_t));
		PVDA_ASSERT(pvdai_znx_mul(module, expected, u, in_poly, NULL) == 0);
		for (uint64_t p = 0; p < nn; p++)
			PVDA_ASSERT_MSG(PVDA_EQ(i64, product_coefs[limb * nn + p], expected->ptr[p]), "limb %" PRIu64, limb);
	}

	pvda_znx_free(u);
	pvda_znx_free(in_poly);
	pvda_znx_free(expected);
	pvda_znx_prep_free(module, u_prep);
	pvda_ggsw_free(ggsw);
	pvda_ggsw_free(product);
	DELETE_PVDA_PARAMS_GGSW;
}

PVDA_TEST_P(ggsw_ciphertext, prep_new, PvdaTstParams, default_params_fn)
{
	INIT_PVDA_PARAMS_GGSW(param);
	PvdaGgswPrep* ggsw_prep = pvda_ggsw_prep_new(module, params_ggsw);
	PVDA_ASSERT(ggsw_prep != NULL);
	PVDA_ASSERT(ggsw_prep->mat != NULL);
	PVDA_ASSERT(ggsw_prep->backend == module);
	PVDA_ASSERT(pvda_ggsw_params_is_equal(&ggsw_prep->params, params_ggsw));
	pvda_ggsw_prep_free(ggsw_prep);
	pvda_ggsw_prep_free(NULL);
	DELETE_PVDA_PARAMS_GGSW;
}

PVDA_TEST(ggsw_errors, mismatched_layouts_and_backends)
{
	PvdaBackend* module = pvda_test_backend(256);
	PvdaBackend* other  = pvda_test_backend(256);
	PvdaGlweParams row  = pvda_test_glwe_params(256, 1, 12, 8);
	PvdaGlweParams in   = pvda_test_glwe_params(256, 1, 12, 6);
	PvdaGlweParams in2  = pvda_test_glwe_params(256, 1, 12, 4);
	PvdaGlweParams row9 = pvda_test_glwe_params(512, 1, 12, 8);
	PvdaGgswParams p, p2, p9;
	PVDA_ASSERT(pvda_ggsw_params_init(&p, &in, &row) == 0);
	PVDA_ASSERT(pvda_ggsw_params_init(&p2, &in2, &row) == 0);
	PVDA_ASSERT(pvda_ggsw_params_init(&p9, &row9, &row9) == 0);

	PVDA_ASSERT(pvda_ggsw_new(module, &p9) == NULL);
	PVDA_ASSERT(pvda_ggsw_prep_new(module, &p9) == NULL);

	PvdaGgsw* a         = pvda_ggsw_new(module, &p);
	PvdaGgsw* b         = pvda_ggsw_new(module, &p2);
	PvdaGgsw* o         = pvda_ggsw_new(other, &p);
	PvdaGgswPrep* a_pre = pvda_ggsw_prep_new(module, &p);
	PvdaGgswPrep* o_pre = pvda_ggsw_prep_new(other, &p);
	PvdaGlwe* x         = pvda_glwe_new(module, &row);
	PvdaGlwe* y         = pvda_glwe_new(module, &row);
	PvdaGlweParams row2 = pvda_test_glwe_params(256, 2, 12, 9);
	PvdaGlwe* x2        = pvda_glwe_new(module, &row2);

	PVDA_ASSERT(PVDA_EQ(int, pvda_ggsw_add(module, a, a, b), PVDA_STATUS_SIZE_MISMATCH));
	PVDA_ASSERT(PVDA_EQ(int, pvda_ggsw_add(module, a, a, o), PVDA_STATUS_INVALID_ARGUMENT));
	PVDA_ASSERT(PVDA_EQ(int, pvda_ggsw_normalize(module, a, b), PVDA_STATUS_SIZE_MISMATCH));
	PVDA_ASSERT(PVDA_EQ(int, pvda_ggsw_prepare(module, a_pre, b), PVDA_STATUS_SIZE_MISMATCH));
	PVDA_ASSERT(PVDA_EQ(int, pvda_ggsw_prepare(module, o_pre, a), PVDA_STATUS_INVALID_ARGUMENT));
	PVDA_ASSERT(PVDA_EQ(int, pvda_glwe_external_product(module, &x->v, &y->v, o_pre), PVDA_STATUS_INVALID_ARGUMENT));
	PVDA_ASSERT(PVDA_EQ(int, pvda_glwe_external_product(module, &x->v, &x2->v, a_pre), PVDA_STATUS_SIZE_MISMATCH));
	PVDA_ASSERT(PVDA_EQ(int, pvda_glwe_external_product(module, &x2->v, &x->v, a_pre), PVDA_STATUS_SIZE_MISMATCH));

	pvda_glwe_free(x2);
	pvda_glwe_free(x);
	pvda_glwe_free(y);
	pvda_ggsw_prep_free(a_pre);
	pvda_ggsw_prep_free(o_pre);
	pvda_ggsw_free(a);
	pvda_ggsw_free(b);
	pvda_ggsw_free(o);
	pvda_backend_free(other);
	pvda_backend_free(module);
}
