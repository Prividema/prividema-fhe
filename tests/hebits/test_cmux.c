#include <inttypes.h>
#include <math.h>
#include <stdint.h>
#include <stdlib.h>
#include <string.h>

#include "pvda/common/status.h"
#include "pvda/ggsw/ggsw.h"
#include "pvda/glwe/glwe.h"
#include "pvda/glwe/sk.h"
#include "pvda/hebits/cmux.h"
#include "pvda/poly/biv.h"
#include "pvda/poly/sample.h"
#include "pvda/poly/univ.h"
#include "pvda_test.h"
#include "test_utils.h"

static PvdaTestParamTable hebits_params_fn(void)
{
	static PvdaTstParams params[] = {
	    {.nn = 64, .k = 1, .kappa = 7, .nb_limbs = 10, .ciphertext_nb_limbs_tilde = 6},
	    {.nn = 64, .k = 1, .kappa = 12, .nb_limbs = 8, .ciphertext_nb_limbs_tilde = 4},
	    {.nn = 32, .k = 2, .kappa = 7, .nb_limbs = 15, .ciphertext_nb_limbs_tilde = 9},
	    // One limb less in the body than in the mask
	    {.nn = 64, .k = 1, .kappa = 7, .nb_limbs = 9, .ciphertext_nb_limbs_tilde = 5},
	    {.nn = 32, .k = 2, .kappa = 7, .nb_limbs = 14, .ciphertext_nb_limbs_tilde = 8},
	};
	return PVDA_TEST_PARAMS(params);
}

static PvdaTestParamTable hebits_full_scale_params_fn(void)
{
	static PvdaTstParams params[] = {
	    {.nn = 1024, .k = 1, .kappa = 7, .nb_limbs = 10, .ciphertext_nb_limbs_tilde = 6, .sigma = -25},
	    {.nn = 2048, .k = 1, .kappa = 12, .nb_limbs = 8, .ciphertext_nb_limbs_tilde = 4},
	};
	return PVDA_TEST_PARAMS(params);
}

/** @brief A key, n encrypted random messages and encryptions of the bits 0 and 1. */
typedef struct
{
	const PvdaBackend* module;
	uint64_t n;
	PvdaGlweSkPrep* sk;
	PvdaTnx** m;
	PvdaGlwe** ct;
	PvdaGlweView* views;  ///< Views of ct
	PvdaGgswPrep* bit[2];
	PvdaGlwe* res;
} Ctx;

static Ctx ctx_new(const PvdaBackend* module, const PvdaGgswParams* params, const PvdaNoise* noise, uint64_t n)
{
	const PvdaGlweParams* p = &params->row;
	Ctx c                   = {.module = module, .n = n};
	c.sk                    = pvda_glwe_sk_prep_new(module, p);
	c.res                   = pvda_glwe_new(module, p);
	c.m                     = malloc(n * sizeof(*c.m));
	c.ct                    = malloc(n * sizeof(*c.ct));
	c.views                 = malloc(n * sizeof(*c.views));
	PvdaGlweSk* sk          = pvda_glwe_sk_new(p);
	PvdaGgsw* ggsw          = pvda_ggsw_new(module, params);
	PvdaZnx* bit            = pvda_znx_new(p->nn);
	PVDA_ASSERT(c.sk && c.res && c.m && c.ct && c.views && sk && ggsw && bit);
	PVDA_ASSERT(pvda_glwe_sk_sample_ternary(pvda_test_rng(), sk) == 0);
	PVDA_ASSERT(pvda_glwe_sk_prepare(module, c.sk, sk) == 0);
	for (uint64_t i = 0; i < n; ++i)
	{
		c.m[i]  = pvda_tnx_new(p->nn);
		c.ct[i] = pvda_glwe_new(module, p);
		PVDA_ASSERT(c.m[i] && c.ct[i]);
		PVDA_ASSERT(pvda_tnx_sample_uniform(pvda_test_rng(), c.m[i]) == 0);
		PVDA_ASSERT(pvda_test_glwe_encrypt_tnx(module, &c.ct[i]->v, c.sk, c.m[i], noise) == 0);
		c.views[i] = c.ct[i]->v;
	}
	memset(bit->ptr, 0, bit->nn * sizeof(*bit->ptr));
	for (int b = 0; b < 2; ++b)
	{
		bit->ptr[0] = b;
		c.bit[b]    = pvda_ggsw_prep_new(module, params);
		PVDA_ASSERT(c.bit[b] != NULL);
		PVDA_ASSERT(pvda_ggsw_encrypt(module, pvda_test_rng(), ggsw, c.sk, bit, noise) == 0);
		PVDA_ASSERT(pvda_ggsw_prepare(module, c.bit[b], ggsw) == 0);
	}
	pvda_znx_free(bit);
	pvda_ggsw_free(ggsw);
	pvda_glwe_sk_free(sk);
	return c;
}

static void ctx_free(Ctx* c)
{
	for (uint64_t i = 0; i < c->n; ++i)
	{
		pvda_tnx_free(c->m[i]);
		pvda_glwe_free(c->ct[i]);
	}
	free(c->m);
	free(c->ct);
	free(c->views);
	pvda_ggsw_prep_free(c->bit[0]);
	pvda_ggsw_prep_free(c->bit[1]);
	pvda_glwe_free(c->res);
	pvda_glwe_sk_prep_free(c->sk);
}

/** @brief Bound on the variance of the rounding to nb_limbs limbs. */
static double get_rounding_var(uint64_t log2_base, uint64_t nb_limbs)
{
	return ldexp(1.0, -2 * (int)(log2_base * nb_limbs));
}

/**
 * @brief Asserts that a decrypts to m, for a the result of depth successive CMuxes on encryptions of noise sigma.
 *
 * A CMux adds the noise of the rows times digits of variance at most 4^log2_base / 6, and the rounding of its input to
 * the limbs of params->in times 1 and the ternary key.
 */
static void assert_decrypts_to(const Ctx* c, const PvdaGgswParams* params, const PvdaGlweView* a, const PvdaTnx* m,
                               double sigma, uint64_t depth)
{
	const PvdaGlweParams *in = &params->in, *row = &params->row;
	double nn        = (double)row->nn;
	double key_terms = (double)row->k * nn * 2 / 3;
	double row_var   = sigma * sigma + key_terms * get_rounding_var(row->log2_base, row->nb_limbs_mask) +
	                   get_rounding_var(row->log2_base, row->nb_limbs_body);
	double cmux_var  = (double)in->nb_limbs * nn * ldexp(1.0, 2 * (int)in->log2_base) / 6 * row_var;
	cmux_var += key_terms * get_rounding_var(in->log2_base, in->nb_limbs_mask) +
	            get_rounding_var(in->log2_base, in->nb_limbs_body);
	double bound = 8 * sqrt(row_var + (double)depth * cmux_var);
	PVDA_ASSERT_MSG(bound < 0.01, "the parameters leave no room for a message: bound %g", bound);

	PvdaBiv* biv = pvda_biv_new(c->module, a->params.nb_limbs_mask, a->params.log2_base);
	PvdaTnx* tnx = pvda_tnx_new(a->params.nn);
	PVDA_ASSERT(biv && tnx);
	PVDA_ASSERT(pvda_glwe_decrypt(c->module, &biv->v, c->sk, a) == 0);
	PVDA_ASSERT(pvda_biv_to_tnx(c->module, tnx, &biv->v, 0) == 0);
	for (uint64_t i = 0; i < m->nn; ++i)
	{
		double err = fabs(ldexp((double)(int64_t)(tnx->ptr[i] - m->ptr[i]), -64));
		PVDA_ASSERT_MSG(err < bound, "coefficient %" PRIu64 ": error %g, bound %g", i, err, bound);
	}
	pvda_tnx_free(tnx);
	pvda_biv_free(biv);
}

/** @brief The bits of s, least significant first. */
static void set_selection(const Ctx* c, const PvdaGgswPrep** sel, uint64_t nb_sel, uint64_t s)
{
	for (uint64_t j = 0; j < nb_sel; ++j) sel[j] = c->bit[(s >> j) & 1];
}

// =============================================
// |                                           |
// |              CMux                         |
// |                                           |
// =============================================

PVDA_TEST_P(hebits_cmux, selects_and_allows_aliasing, PvdaTstParams, hebits_params_fn)
{
	INIT_PVDA_PARAMS_GGSW(param);
	for (int noisy = 0; noisy < 2; ++noisy)
	{
		const PvdaNoise* e = noisy ? &noise : &pvda_test_no_noise;
		Ctx c              = ctx_new(module, params_ggsw, e, 2);
		PvdaGlwe* aliased  = pvda_glwe_new(module, params_glwe);
		PVDA_ASSERT(aliased != NULL);
		for (int b = 0; b < 2; ++b)
		{
			PVDA_ASSERT(pvda_hebits_cmux(module, &c.res->v, &c.views[0], &c.views[1], c.bit[b], 1) == 0);
			assert_decrypts_to(&c, params_ggsw, &c.res->v, c.m[b], e->sigma, 1);

			PVDA_ASSERT(pvda_glwe_copy(module, &aliased->v, &c.views[0]) == 0);
			PVDA_ASSERT(pvda_hebits_cmux(module, &aliased->v, &aliased->v, &c.views[1], c.bit[b], 1) == 0);
			PVDA_ASSERT(pvda_test_glwe_is_equal(&aliased->v, &c.res->v));
			PVDA_ASSERT(pvda_glwe_copy(module, &aliased->v, &c.views[1]) == 0);
			PVDA_ASSERT(pvda_hebits_cmux(module, &aliased->v, &c.views[0], &aliased->v, c.bit[b], 1) == 0);
			PVDA_ASSERT(pvda_test_glwe_is_equal(&aliased->v, &c.res->v));

			PVDA_ASSERT(pvda_hebits_cmux(module, &c.res->v, &c.views[0], &c.views[1], c.bit[b], 0) == 0);
			assert_decrypts_to(&c, params_ggsw, &c.res->v, c.m[b], e->sigma, 1);
		}
		pvda_glwe_free(aliased);
		ctx_free(&c);
	}
	DELETE_PVDA_PARAMS_GGSW;
}

// With noiseless ciphertexts, the error is the rounding of b - a to the limbs of the selector: one rounding, of variance
// 1/12 of a unit squared per digit, when b - a is normalized with all its limbs
PVDA_TEST(hebits_cmux, normalized_difference_is_rounded_once)
{
	enum { NN = 256, PAIRS = 32 };
	PvdaBackend* module = pvda_test_backend(NN);
	PvdaSeed seed       = {{5}};
	pvda_test_set_rng(PVDA_RNG_CPU, &seed);
	PvdaGlweParams row = pvda_test_glwe_params(NN, 1, 7, 12), in = pvda_test_glwe_params(NN, 1, 7, 6);
	PvdaGgswParams params;
	PVDA_ASSERT(pvda_ggsw_params_init(&params, &in, &row) == 0);
	Ctx c        = ctx_new(module, &params, &pvda_test_no_noise, 2 * PAIRS);
	PvdaBiv* dec = pvda_biv_new(module, row.nb_limbs_mask, row.log2_base);
	PvdaTnx* tnx = pvda_tnx_new(NN);
	PVDA_ASSERT(dec && tnx);
	double sum = 0;
	for (int i = 0; i < PAIRS; ++i)
	{
		const PvdaGlweView *a = &c.views[2 * i], *b = &c.views[2 * i + 1];
		PVDA_ASSERT(pvda_hebits_cmux(module, &c.res->v, a, b, c.bit[1], 1) == 0);
		PVDA_ASSERT(pvda_glwe_decrypt(module, &dec->v, c.sk, &c.res->v) == 0);
		PVDA_ASSERT(pvda_biv_to_tnx(module, tnx, &dec->v, 0) == 0);
		for (int j = 0; j < NN; ++j)
		{
			double err = ldexp((double)(int64_t)(tnx->ptr[j] - c.m[2 * i + 1]->ptr[j]), -64);
			sum += err * err;
		}
	}
	double unit     = ldexp(1.0, -3 * 7);
	double expected = unit * unit / 12 * (NN * 2.0 / 3 + 1);
	double ratio    = sqrt(sum / (PAIRS * NN) / expected);
	PVDA_ASSERT_MSG(ratio > 0.8 && ratio < 1.2, "standard deviation %g times the expected one", ratio);
	pvda_tnx_free(tnx);
	pvda_biv_free(dec);
	ctx_free(&c);
	pvda_backend_free(module);
}

PVDA_TEST_P(hebits_cmux, matches_its_definition_for_any_output_size, PvdaTstParams, hebits_params_fn)
{
	INIT_PVDA_PARAMS_GGSW(param);
	Ctx c            = ctx_new(module, params_ggsw, &noise, 2);
	PvdaGlwe* diff   = pvda_glwe_new(module, params_glwe);
	PvdaGlwe* wanted = pvda_glwe_new(module, params_glwe);
	PvdaGlwe* out    = pvda_glwe_new(module, params_glwe);
	PVDA_ASSERT(diff && wanted && out);
	uint64_t k1 = params_glwe->k + 1;
	for (int normalize = 0; normalize < 2; ++normalize)
	{
		// Without normalization, the product ignores the limbs beyond those of the selector
		PVDA_ASSERT(pvda_glwe_sub(module, &diff->v, &c.views[1], &c.views[0]) == 0);
		if (normalize) PVDA_ASSERT(pvda_glwe_normalize(module, &diff->v, &diff->v) == 0);
		PVDA_ASSERT(pvda_glwe_external_product(module, &wanted->v, &diff->v, c.bit[1]) == 0);
		PVDA_ASSERT(pvda_glwe_add(module, &wanted->v, &wanted->v, &c.views[0]) == 0);

		// An output with fewer limbs holds the first limbs of the result, also when it shares the memory of a
		for (uint64_t nb_limbs = k1; nb_limbs <= params_glwe->nb_limbs; nb_limbs += k1)
		{
			PvdaGlweView res = out->v;
			PVDA_ASSERT(pvda_glwe_params_init(&res.params, params_glwe->nn, params_glwe->k, params_glwe->log2_base,
			                                  nb_limbs) == 0);
			PvdaGlweView first = wanted->v;
			first.params       = res.params;
			PVDA_ASSERT(pvda_hebits_cmux(module, &res, &c.views[0], &c.views[1], c.bit[1], normalize) == 0);
			PVDA_ASSERT(pvda_test_glwe_is_equal(&res, &first));
			PVDA_ASSERT(pvda_glwe_copy(module, &out->v, &c.views[0]) == 0);
			PVDA_ASSERT(pvda_hebits_cmux(module, &res, &out->v, &c.views[1], c.bit[1], normalize) == 0);
			PVDA_ASSERT(pvda_test_glwe_is_equal(&res, &first));
		}
	}
	pvda_glwe_free(out);
	pvda_glwe_free(wanted);
	pvda_glwe_free(diff);
	ctx_free(&c);
	DELETE_PVDA_PARAMS_GGSW;
}

// =============================================
// |                                           |
// |              CMux tree                    |
// |                                           |
// =============================================

PVDA_TEST_P(hebits_cmux_tree, every_selection_among_64, PvdaTstParams, hebits_params_fn)
{
	INIT_PVDA_PARAMS_GGSW(param);
	Ctx c = ctx_new(module, params_ggsw, &noise, 64);
	const PvdaGgswPrep* sel[6];
	for (uint64_t s = 0; s < 64; ++s)
	{
		set_selection(&c, sel, 6, s);
		PVDA_ASSERT(pvda_hebits_cmux_tree(module, &c.res->v, c.views, 64, sel, 6) == 0);
		assert_decrypts_to(&c, params_ggsw, &c.res->v, c.m[s], noise.sigma, 6);
	}
	ctx_free(&c);
	DELETE_PVDA_PARAMS_GGSW;
}

PVDA_TEST_P(hebits_cmux_tree, full_scale, PvdaTstParams, hebits_full_scale_params_fn)
{
	INIT_PVDA_PARAMS_GGSW(param);
	Ctx c = ctx_new(module, params_ggsw, &noise, 64);
	const PvdaGgswPrep* sel[6];
	const uint64_t selections[] = {0, 63, pvda_test_rand64() % 64, pvda_test_rand64() % 64};
	for (size_t i = 0; i < sizeof(selections) / sizeof(selections[0]); ++i)
	{
		set_selection(&c, sel, 6, selections[i]);
		PVDA_ASSERT(pvda_hebits_cmux_tree(module, &c.res->v, c.views, 64, sel, 6) == 0);
		assert_decrypts_to(&c, params_ggsw, &c.res->v, c.m[selections[i]], noise.sigma, 6);
	}
	ctx_free(&c);
	DELETE_PVDA_PARAMS_GGSW;
}

/** @brief A backend, and a GGSW layout whose rows and input are GLWEs of 4 limbs in base 2^12, for k = 1. */
static PvdaBackend* small_backend(PvdaGgswParams* params)
{
	PvdaBackend* module = pvda_test_backend(16);
	PvdaGlweParams p    = pvda_test_glwe_params(16, 1, 12, 8);
	PVDA_ASSERT(module != NULL);
	PVDA_ASSERT(pvda_ggsw_params_init(params, &p, &p) == 0);
	return module;
}

PVDA_TEST(hebits_cmux_tree, any_number_of_inputs)
{
	enum { max_n = 11, nb_sel = 4 };
	PvdaGgswParams params;
	PvdaBackend* module = small_backend(&params);
	Ctx c               = ctx_new(module, &params, &pvda_test_no_noise, max_n);
	const PvdaGgswPrep* sel[nb_sel];
	for (uint64_t n = 1; n <= max_n; ++n)
	{
		for (uint64_t s = 0; s < n; ++s)
		{
			set_selection(&c, sel, nb_sel, s);
			PVDA_ASSERT(pvda_hebits_cmux_tree(module, &c.res->v, c.views, n, sel, nb_sel) == 0);
			assert_decrypts_to(&c, &params, &c.res->v, c.m[s], 0, nb_sel);
		}
	}
	ctx_free(&c);
	pvda_backend_free(module);
}

PVDA_TEST(hebits_cmux_tree, output_is_an_input)
{
	enum { max_n = 11, nb_sel = 4 };
	PvdaGgswParams params;
	PvdaBackend* module = small_backend(&params);
	Ctx c               = ctx_new(module, &params, &pvda_test_no_noise, max_n);
	PvdaGlwe* saved     = pvda_glwe_new(module, &params.row);
	PVDA_ASSERT(saved != NULL);
	const PvdaGgswPrep* sel[nb_sel];
	for (uint64_t n = 1; n <= max_n; ++n)
	{
		for (uint64_t i = 0; i < n; ++i)
		{
			set_selection(&c, sel, nb_sel, pvda_test_rand64() % n);
			PVDA_ASSERT(pvda_hebits_cmux_tree(module, &c.res->v, c.views, n, sel, nb_sel) == 0);
			PVDA_ASSERT(pvda_glwe_copy(module, &saved->v, &c.views[i]) == 0);
			PVDA_ASSERT(pvda_hebits_cmux_tree(module, &c.views[i], c.views, n, sel, nb_sel) == 0);
			PVDA_ASSERT_MSG(pvda_test_glwe_is_equal(&c.views[i], &c.res->v), "n %" PRIu64 ", output %" PRIu64, n, i);
			PVDA_ASSERT(pvda_glwe_copy(module, &c.views[i], &saved->v) == 0);
		}
	}
	pvda_glwe_free(saved);
	ctx_free(&c);
	pvda_backend_free(module);
}

PVDA_TEST(hebits_cmux_tree, rejects_invalid_arguments)
{
	PvdaGgswParams params;
	PvdaBackend* module = small_backend(&params);
	PvdaBackend* other  = small_backend(&params);
	Ctx c               = ctx_new(module, &params, &pvda_test_no_noise, 3);
	Ctx d               = ctx_new(other, &params, &pvda_test_no_noise, 1);
	const PvdaGgswPrep* sel[2];
	set_selection(&c, sel, 2, 0);

	PVDA_ASSERT(
	    PVDA_EQ(int, pvda_hebits_cmux_tree(module, &c.res->v, c.views, 0, sel, 2), PVDA_STATUS_INVALID_ARGUMENT));
	PVDA_ASSERT(
	    PVDA_EQ(int, pvda_hebits_cmux_tree(module, &c.res->v, c.views, 3, sel, 1), PVDA_STATUS_INVALID_ARGUMENT));

	// Objects of another backend
	PVDA_ASSERT(PVDA_EQ(int, pvda_hebits_cmux(module, &c.res->v, &c.views[0], &c.views[1], d.bit[0], 0),
	                    PVDA_STATUS_INVALID_ARGUMENT));
	PVDA_ASSERT(PVDA_EQ(int, pvda_hebits_cmux(module, &c.res->v, &c.views[0], &d.views[0], c.bit[0], 0),
	                    PVDA_STATUS_INVALID_ARGUMENT));

	// For a tree, whichever input it is: a node without sibling is copied
	for (uint64_t n = 1; n <= 3; ++n)
		for (uint64_t i = 0; i < n; ++i)
		{
			PvdaGlweView views[3] = {c.views[0], c.views[1], c.views[2]};
			views[i]              = d.views[0];
			PVDA_ASSERT_MSG(
			    PVDA_EQ(int, pvda_hebits_cmux_tree(module, &c.res->v, views, n, sel, 2), PVDA_STATUS_INVALID_ARGUMENT),
			    "input %d of %d", (int)i, (int)n);
		}

	// Another ring dimension
	PvdaBackend* larger = pvda_test_backend(32);
	PVDA_ASSERT(PVDA_EQ(int, pvda_hebits_cmux(larger, &c.res->v, &c.views[0], &c.views[1], c.bit[0], 0),
	                    PVDA_STATUS_SIZE_MISMATCH));
	PVDA_ASSERT(PVDA_EQ(int, pvda_hebits_cmux_tree(larger, &c.res->v, c.views, 3, sel, 2), PVDA_STATUS_SIZE_MISMATCH));
	PvdaGlweParams r = pvda_test_glwe_params(32, 1, 12, 8);
	PvdaGlwe* wide   = pvda_glwe_new(larger, &r);
	PVDA_ASSERT(wide != NULL);
	PVDA_ASSERT(PVDA_EQ(int, pvda_hebits_cmux(module, &wide->v, &c.views[0], &c.views[1], c.bit[0], 0),
	                    PVDA_STATUS_SIZE_MISMATCH));
	const PvdaGlweView mixed[2] = {c.views[0], wide->v};
	PVDA_ASSERT(PVDA_EQ(int, pvda_hebits_cmux_tree(module, &c.res->v, mixed, 2, sel, 1), PVDA_STATUS_SIZE_MISMATCH));
	pvda_glwe_free(wide);
	pvda_backend_free(larger);

	// Another base
	PvdaGlweParams q = pvda_test_glwe_params(16, 1, 13, 8);
	PvdaGlwe* ct     = pvda_glwe_new(module, &q);
	PVDA_ASSERT(ct != NULL);
	PVDA_ASSERT(PVDA_EQ(int, pvda_hebits_cmux(module, &c.res->v, &c.views[0], &ct->v, c.bit[0], 0),
	                    PVDA_STATUS_INVALID_ARGUMENT));
	pvda_glwe_free(ct);

	ctx_free(&d);
	ctx_free(&c);
	pvda_backend_free(other);
	pvda_backend_free(module);
}
