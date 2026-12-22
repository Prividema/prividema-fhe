#include <stdint.h>
#include <string.h>

#include "adapter/backend_internal.h"
#include "common/scratch_internal.h"
#include "pvda/poly/biv.h"
#include "pvda/poly/sample.h"
#include "pvda/poly/univ.h"
#include "pvda_test.h"
#include "test_utils.h"

enum { nn = 64, nrows = 3, ncols = 4 };

typedef struct
{
	PvdaBackend* be;
	PvdaZnx *a, *b, *c;
	PvdaZnxDft* a_dft;
	PvdaBiv *vec, *mat, *res;
	PvdaBivDft *vec_dft, *res_dft;
	PvdaBivPrep* vec_prep;
	PvdaMatPrep* mat_prep;
} Ctx;

static Ctx ctx_new(void)
{
	Ctx x      = {.be = pvda_test_backend(nn)};
	x.a        = pvda_znx_new(nn);
	x.b        = pvda_znx_new(nn);
	x.c        = pvda_znx_new(nn);
	x.a_dft    = pvdai_znx_dft_new(x.be);
	x.vec      = pvda_biv_new(x.be, nrows, 12);
	x.mat      = pvda_biv_new(x.be, nrows * ncols, 12);
	x.res      = pvda_biv_new(x.be, ncols, 12);
	x.vec_dft  = pvdai_biv_dft_new(x.be, nrows);
	x.res_dft  = pvdai_biv_dft_new(x.be, ncols);
	x.vec_prep = pvdai_biv_prep_new(x.be, nrows);
	x.mat_prep = pvdai_mat_prep_new(x.be, nrows, ncols);
	PVDA_ASSERT(x.a && x.b && x.c && x.a_dft && x.vec && x.mat && x.res);
	PVDA_ASSERT(x.vec_dft && x.res_dft && x.vec_prep && x.mat_prep);
	for (int i = 0; i < nn; ++i)
	{
		x.a->ptr[i] = (int64_t)(pvda_test_rand64() % 2001) - 1000;
		x.b->ptr[i] = (int64_t)(pvda_test_rand64() % 2001) - 1000;
	}
	PVDA_ASSERT(pvda_biv_sample_uniform_pow2(x.be, pvda_test_rng(), &x.vec->v, 12) == 0);
	PVDA_ASSERT(pvda_biv_sample_uniform_pow2(x.be, pvda_test_rng(), &x.mat->v, 12) == 0);
	PVDA_ASSERT(pvdai_znx_coef_to_dft(x.be, x.a_dft, x.a) == 0);
	PVDA_ASSERT(pvdai_biv_coef_to_dft(x.be, x.vec_dft, &x.vec->v, nrows) == 0);
	PVDA_ASSERT(pvdai_biv_coef_to_prep(x.be, x.vec_prep, &x.vec->v, nrows, NULL) == 0);
	PVDA_ASSERT(pvdai_mat_coef_to_prep(x.be, x.mat_prep, &x.mat->v, nrows, ncols, NULL) == 0);
	return x;
}

static void ctx_free(Ctx* x)
{
	pvdai_mat_prep_free(x->be, x->mat_prep);
	pvdai_biv_prep_free(x->be, x->vec_prep);
	pvdai_biv_dft_free(x->be, x->res_dft);
	pvdai_biv_dft_free(x->be, x->vec_dft);
	pvda_biv_free(x->res);
	pvda_biv_free(x->mat);
	pvda_biv_free(x->vec);
	pvdai_znx_dft_free(x->be, x->a_dft);
	pvda_znx_free(x->c);
	pvda_znx_free(x->b);
	pvda_znx_free(x->a);
	pvda_backend_free(x->be);
}

// Each function runs with the given scratch and leaves its result in x->c or x->res
static int run_znx_mul(Ctx* x, PvdaScratch* s) { return pvdai_znx_mul(x->be, x->c, x->a, x->b, s); }

static int run_znx_dft_to_coef(Ctx* x, PvdaScratch* s) { return pvdai_znx_dft_to_coef(x->be, x->c, x->a_dft, s); }

static int run_normalize(Ctx* x, PvdaScratch* s) { return pvdai_biv_normalize(x->be, 12, &x->res->v, &x->vec->v, s); }

static int run_biv_dft_to_coef(Ctx* x, PvdaScratch* s)
{
	return pvdai_biv_dft_to_coef(x->be, &x->res->v, x->vec_dft, nrows, s);
}

static int store_res_dft(Ctx* x) { return pvdai_biv_dft_to_coef(x->be, &x->res->v, x->res_dft, ncols, NULL); }

static int run_vmp(Ctx* x, PvdaScratch* s)
{
	int status = pvdai_biv_vmp(x->be, x->res_dft, ncols, &x->vec->v, x->mat_prep, nrows, ncols, s);
	return status ? status : store_res_dft(x);
}

static int run_dft_vmp(Ctx* x, PvdaScratch* s)
{
	int status = pvdai_biv_dft_vmp(x->be, x->res_dft, ncols, x->vec_dft, nrows, x->mat_prep, nrows, ncols, s);
	return status ? status : store_res_dft(x);
}

static int run_prep_vmp(Ctx* x, PvdaScratch* s)
{
	int status = pvdai_biv_prep_vmp(x->be, x->res_dft, ncols, x->vec_prep, nrows, x->mat_prep, nrows, ncols, s);
	return status ? status : store_res_dft(x);
}

static int run_vec_prepare(Ctx* x, PvdaScratch* s)
{
	int status = pvdai_biv_coef_to_prep(x->be, x->vec_prep, &x->vec->v, nrows, s);
	return status ? status : run_prep_vmp(x, NULL);
}

static int run_mat_prepare(Ctx* x, PvdaScratch* s)
{
	int status = pvdai_mat_coef_to_prep(x->be, x->mat_prep, &x->mat->v, nrows, ncols, s);
	return status ? status : run_vmp(x, NULL);
}

// A scratch of the size given by the query is enough and gives the same result as NULL. A smaller one is an error.
PVDA_TEST(adapter_scratch, queries_give_the_exact_size)
{
	Ctx x                = ctx_new();
	const PvdaBackend* b = x.be;
	const struct
	{
		const char* name;
		int (*run)(Ctx*, PvdaScratch*);
		size_t bytes;
	} cases[] = {
	    {"znx_mul", run_znx_mul, pvdai_znx_mul_scratch_bytes(b)},
	    {"znx_dft_to_coef", run_znx_dft_to_coef, pvdai_znx_dft_to_coef_scratch_bytes(b)},
	    {"biv_normalize", run_normalize, pvdai_biv_normalize_scratch_bytes(b)},
	    {"biv_dft_to_coef", run_biv_dft_to_coef, pvdai_biv_dft_to_coef_scratch_bytes(b)},
	    {"biv_vmp", run_vmp, pvdai_biv_vmp_scratch_bytes(b, ncols, nrows, nrows, ncols)},
	    {"biv_dft_vmp", run_dft_vmp, pvdai_biv_dft_vmp_scratch_bytes(b, ncols, nrows, nrows, ncols)},
	    {"biv_prep_vmp", run_prep_vmp, pvdai_biv_prep_vmp_scratch_bytes(b, ncols, nrows, nrows, ncols)},
	    {"biv_coef_to_prep", run_vec_prepare, pvdai_biv_coef_to_prep_scratch_bytes(b, nrows, nrows)},
	    {"mat_coef_to_prep", run_mat_prepare, pvdai_mat_coef_to_prep_scratch_bytes(b, nrows, ncols)},
	};
	for (size_t i = 0; i < sizeof(cases) / sizeof(cases[0]); ++i)
	{
		int64_t c[nn];
		memset(x.c->ptr, 0, sizeof(c));
		PVDA_ASSERT(pvda_biv_zero(b, &x.res->v) == 0);
		PVDA_ASSERT_MSG(cases[i].run(&x, NULL) == 0, "%s", cases[i].name);
		memcpy(c, x.c->ptr, sizeof(c));
		const int64_t* res = pvda_test_biv_coefs(&x.res->v);

		memset(x.c->ptr, 0, sizeof(c));
		PVDA_ASSERT(pvda_biv_zero(b, &x.res->v) == 0);
		PvdaScratch* exact = pvdai_scratch_new(cases[i].bytes);
		PVDA_ASSERT(exact != NULL);
		// Twice: the scratch is given back in full
		for (int r = 0; r < 2; ++r) PVDA_ASSERT_MSG(cases[i].run(&x, exact) == 0, "%s", cases[i].name);
		PVDA_ASSERT_MSG(memcmp(c, x.c->ptr, sizeof(c)) == 0, "%s", cases[i].name);
		PVDA_ASSERT_MSG(memcmp(res, pvda_test_biv_coefs(&x.res->v), ncols * nn * sizeof(int64_t)) == 0, "%s",
		                cases[i].name);
		pvdai_scratch_free(exact);

		if (cases[i].bytes == 0) continue;
		PvdaScratch* small = pvdai_scratch_new(cases[i].bytes - 1 - (cases[i].bytes - 1) % 64);
		PVDA_ASSERT(small != NULL);
		PVDA_ASSERT_MSG(cases[i].run(&x, small) != 0, "%s", cases[i].name);
		pvdai_scratch_free(small);
	}
	ctx_free(&x);
}
