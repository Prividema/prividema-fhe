#include <math.h>
#include <stdint.h>
#include <stdlib.h>

#include "common/math_internal.h"
#include "pvda/common/status.h"
#include "pvda/ggsw/expand.h"
#include "pvda/ggsw/gadget.h"
#include "pvda/ggsw/ggsw.h"
#include "pvda/ggsw/key.h"
#include "pvda/ggsw/params.h"
#include "pvda/glwe/dft.h"
#include "pvda/glwe/glwe.h"
#include "pvda/poly/biv.h"
#include "pvda/poly/sample.h"
#include "pvda/poly/univ.h"
#include "pvda_test.h"
#include "random_params.h"
#include "test_utils.h"

// Properties of the products and keys of the GGSW layer, on random layouts, keys and noises.

#define DRAWS           25

#define ASSERT_OK(call) PVDA_ASSERT(PVDA_EQ(int, (call), PVDA_STATUS_OK))

/** @brief A random key, for rows of at least 40 bits. */
static PvdaTestKey rand_row_key(uint64_t max_log2_base)
{
	const uint64_t nn     = pvda_test_rand_pow2(3, 6);
	PvdaGlweParams params = pvda_test_rand_glwe_params(nn, 3, pvda_test_rand_range(9, max_log2_base), 40);
	return pvda_test_key_new(nn, &params);
}

static PvdaTnx* rand_message(uint64_t nn)
{
	PvdaTnx* m = pvda_tnx_new(nn);
	PVDA_ASSERT(m != NULL);
	ASSERT_OK(pvda_tnx_sample_uniform(pvda_test_rng(), m));
	return m;
}

/** @brief A polynomial with coefficients in [-2, 1]. */
static PvdaZnx* rand_small(uint64_t nn)
{
	PvdaZnx* u = pvda_znx_new(nn);
	PVDA_ASSERT(u != NULL);
	ASSERT_OK(pvda_znx_sample_uniform_pow2(pvda_test_rng(), u, 2));
	return u;
}

static double norm1(const PvdaZnx* u)
{
	double res = 0;
	for (uint64_t i = 0; i < u->nn; ++i) res += fabs((double)u->ptr[i]);
	return res;
}

/**
 * @brief Bound on sum_i d_i · e_i for the errors e_i of nb_rows rows under key, and d_i with digits of log2_base bits:
 * 10 standard deviations.
 */
static double product_err(const PvdaTestKey* key, uint64_t nb_rows, uint64_t log2_base)
{
	return 10 * sqrt((double)(nb_rows * key->params.nn)) * ldexp(key->stdev, (int)log2_base - 1) + ldexp(1.0, -58);
}

PVDA_TEST(ggsw_properties, external_product_multiplies_the_messages)
{
	for (int t = 0; t < DRAWS; ++t)
	{
		PvdaTestKey rows = rand_row_key(16);
		// The input has the k of the rows, in another base
		const uint64_t nn = rows.params.nn, k = rows.params.k, base = pvda_test_rand_range(9, 12);
		PvdaTestKey input     = rows;
		const uint64_t body   = (24 + base - 1) / base;
		input.params          = pvda_test_glwe_params(nn, k, base, k * (body + pvda_test_rand_range(0, 1)) + body);
		input.noise.sigma     = 0;
		const double msg_unit = ldexp(1.0, -(int)(base * body));

		PvdaGgswParams params;
		ASSERT_OK(pvda_ggsw_params_init(&params, &input.params, &rows.params));
		PvdaTnx* m         = rand_message(nn);
		PvdaTnx* um        = pvda_tnx_new(nn);
		PvdaZnx* u         = rand_small(nn);
		PvdaGlwe* ct       = pvda_test_key_encrypt(&input, m);
		PvdaGgsw* ggsw     = pvda_ggsw_new(rows.be, &params);
		PvdaGgswPrep* prep = pvda_ggsw_prep_new(rows.be, &params);
		PvdaGlwe* res      = pvda_glwe_new(rows.be, &rows.params);
		PvdaGlweDft* dft   = pvda_glwe_dft_new(rows.be, &rows.params);
		PVDA_ASSERT(um && ggsw && prep && res && dft);
		ASSERT_OK(pvda_ggsw_encrypt(rows.be, pvda_test_rng(), ggsw, rows.prep, u, &rows.noise));
		ASSERT_OK(pvda_ggsw_prepare(rows.be, prep, ggsw));
		pvda_test_negacyclic_mul(um, u, m);
		const double err = product_err(&rows, input.params.nb_limbs, base) + (norm1(u) + 1) * 4 * msg_unit;

		ASSERT_OK(pvda_glwe_external_product(rows.be, &res->v, &ct->v, prep));
		pvda_test_key_check(&rows, &res->v, um, err);
		ASSERT_OK(pvda_glwe_external_product_to_dft(rows.be, dft, &ct->v, prep));
		ASSERT_OK(pvda_glwe_dft_to_coef(rows.be, &res->v, dft));
		pvda_test_key_check(&rows, &res->v, um, err);

		// GGSW(u) + GGSW(u) is a GGSW of 2u
		ASSERT_OK(pvda_ggsw_add(rows.be, ggsw, ggsw, ggsw));
		ASSERT_OK(pvda_ggsw_normalize(rows.be, ggsw, ggsw));
		ASSERT_OK(pvda_ggsw_prepare(rows.be, prep, ggsw));
		ASSERT_OK(pvda_glwe_external_product(rows.be, &res->v, &ct->v, prep));
		for (uint64_t i = 0; i < nn; ++i) um->ptr[i] *= 2;
		pvda_test_key_check(&rows, &res->v, um, 2 * err);

		pvda_glwe_dft_free(dft);
		pvda_glwe_free(res);
		pvda_ggsw_prep_free(prep);
		pvda_ggsw_free(ggsw);
		pvda_glwe_free(ct);
		pvda_znx_free(u);
		pvda_tnx_free(um);
		pvda_tnx_free(m);
		pvda_test_key_free(&rows);
	}
}

PVDA_TEST(gadget_properties, product_multiplies_a_plaintext)
{
	for (int t = 0; t < DRAWS; ++t)
	{
		PvdaTestKey key   = rand_row_key(16);
		const uint64_t nn = key.params.nn, base = pvda_test_rand_range(2, 12), l = pvda_test_rand_range(1, 5);
		PvdaGadgetParams params;
		ASSERT_OK(pvda_gadget_params_init(&params, &key.params, base, l));
		PvdaZnx* u           = rand_small(nn);
		PvdaBiv* a           = pvda_biv_new(key.be, l, base);
		PvdaTnx* m           = pvda_tnx_new(nn);
		PvdaTnx* um          = pvda_tnx_new(nn);
		PvdaGadget* gadget   = pvda_gadget_new(key.be, &params);
		PvdaGadgetPrep* prep = pvda_gadget_prep_new(key.be, &params);
		PvdaGlwe* res        = pvda_glwe_new(key.be, &key.params);
		PvdaGlweDft* dft     = pvda_glwe_dft_new(key.be, &key.params);
		PvdaBivDft* a_dft    = pvda_biv_dft_new(key.be, l);
		PvdaBivPrep* a_prep  = pvda_biv_prep_new(key.be, l);
		PVDA_ASSERT(a && m && um && gadget && prep && res && dft && a_dft && a_prep);
		ASSERT_OK(pvda_biv_sample_uniform(key.be, pvda_test_rng(), &a->v));
		ASSERT_OK(pvda_biv_to_tnx(key.be, m, &a->v, 0));
		pvda_test_negacyclic_mul(um, u, m);
		ASSERT_OK(pvda_gadget_encrypt(key.be, pvda_test_rng(), gadget, key.prep, u, &key.noise));
		ASSERT_OK(pvda_gadget_prepare(key.be, prep, gadget));
		const double err = product_err(&key, l, base) + ldexp(norm1(u), -60);

		ASSERT_OK(pvda_biv_gadget_product(key.be, &res->v, &a->v, prep));
		pvda_test_key_check(&key, &res->v, um, err);
		ASSERT_OK(pvda_biv_coef_to_dft(key.be, a_dft, &a->v, l));
		ASSERT_OK(pvda_biv_dft_gadget_product(key.be, dft, a_dft, prep));
		ASSERT_OK(pvda_glwe_dft_to_coef(key.be, &res->v, dft));
		pvda_test_key_check(&key, &res->v, um, err);
		ASSERT_OK(pvda_biv_coef_to_prep(key.be, a_prep, &a->v, l));
		ASSERT_OK(pvda_biv_prep_gadget_product(key.be, dft, a_prep, prep));
		ASSERT_OK(pvda_glwe_dft_to_coef(key.be, &res->v, dft));
		pvda_test_key_check(&key, &res->v, um, err);

		pvda_biv_prep_free(key.be, a_prep);
		pvda_biv_dft_free(key.be, a_dft);
		pvda_glwe_dft_free(dft);
		pvda_glwe_free(res);
		pvda_gadget_prep_free(prep);
		pvda_gadget_free(gadget);
		pvda_tnx_free(um);
		pvda_tnx_free(m);
		pvda_biv_free(a);
		pvda_znx_free(u);
		pvda_test_key_free(&key);
	}
}

/** @brief The layout of keys that switch every limb of the masks of the ciphertexts under key. */
static PvdaGadgetParams switch_params(const PvdaTestKey* key)
{
	PvdaGadgetParams res;
	ASSERT_OK(pvda_gadget_params_init(&res, &key->params, key->params.log2_base, key->params.nb_limbs_mask));
	return res;
}

/** @brief Bound on the error added by one key switch. */
static double switch_err(const PvdaTestKey* key)
{
	return product_err(key, key->params.k * key->params.nb_limbs_mask, key->params.log2_base);
}

PVDA_TEST(key_properties, keyswitch_keeps_the_message)
{
	for (int t = 0; t < DRAWS; ++t)
	{
		// Ciphertexts one limb shorter than the rows of the key: the loss of a limb exceeds the noise of the key
		PvdaTestKey old_key = rand_row_key(12);
		const uint64_t k = old_key.params.k, base = old_key.params.log2_base;
		const uint64_t l  = old_key.params.nb_limbs_mask - 1;
		const double unit = ldexp(1.0, -(int)(base * l));
		PvdaTestKey input = old_key;
		input.params      = pvda_test_glwe_params(old_key.params.nn, k, base, l * (k + 1));
		input.noise.sigma = 0;
		PvdaGadgetParams params;
		ASSERT_OK(pvda_gadget_params_init(&params, &old_key.params, base, l));

		// Another key of the same backend
		PvdaTestKey new_key = old_key;
		new_key.sk          = pvda_glwe_sk_new(&old_key.params);
		new_key.prep        = pvda_glwe_sk_prep_new(old_key.be, &old_key.params);
		PvdaTnx* m          = rand_message(old_key.params.nn);
		PvdaGlwe* ct        = pvda_test_key_encrypt(&input, m);
		PvdaGlwe* res       = pvda_glwe_new(old_key.be, &old_key.params);
		PvdaKsk* ksk        = pvda_ksk_new(old_key.be, &params);
		PVDA_ASSERT(new_key.sk && new_key.prep && res && ksk);
		ASSERT_OK(pvda_glwe_sk_sample_ternary(pvda_test_rng(), new_key.sk));
		ASSERT_OK(pvda_glwe_sk_prepare(old_key.be, new_key.prep, new_key.sk));
		ASSERT_OK(pvda_ksk_keygen(old_key.be, pvda_test_rng(), ksk, new_key.prep, old_key.prep, &old_key.noise));

		ASSERT_OK(pvda_glwe_keyswitch(old_key.be, &res->v, &ct->v, ksk));
		pvda_test_key_check(&new_key, &res->v, m, 4 * unit + switch_err(&old_key));

		pvda_ksk_free(ksk);
		pvda_glwe_free(res);
		pvda_glwe_free(ct);
		pvda_tnx_free(m);
		pvda_glwe_sk_prep_free(new_key.prep);
		pvda_glwe_sk_free(new_key.sk);
		pvda_test_key_free(&old_key);
	}
}

/** @brief A new automorphism key of X -> X^p. */
static PvdaAutokey* new_autokey(const PvdaTestKey* key, int64_t p)
{
	const PvdaGadgetParams params = switch_params(key);
	PvdaAutokey* res              = pvda_autokey_new(key->be, &params);
	PVDA_ASSERT(res != NULL);
	ASSERT_OK(pvda_autokey_keygen(key->be, pvda_test_rng(), res, key->prep, p, &key->noise));
	return res;
}

PVDA_TEST(key_properties, automorphisms_compose)
{
	for (int t = 0; t < DRAWS; ++t)
	{
		PvdaTestKey key   = rand_row_key(12);
		const uint64_t nn = key.params.nn;
		const int64_t p   = (int64_t)pvda_test_rand_range(0, 2 * nn - 1) | 1;
		const int64_t q   = (int64_t)pvda_test_rand_range(0, 2 * nn - 1) | 1;
		PvdaTnx* m        = rand_message(nn);
		PvdaTnx* expected = pvda_tnx_new(nn);
		PvdaGlwe* ct      = pvda_test_key_encrypt(&key, m);
		PvdaAutokey* kp   = new_autokey(&key, p);
		PvdaAutokey* kq   = new_autokey(&key, q);
		PVDA_ASSERT(expected != NULL);

		ASSERT_OK(pvda_glwe_automorphism(key.be, &ct->v, &ct->v, kq));
		pvda_test_automorphism(expected, m, q);
		pvda_test_key_check(&key, &ct->v, expected, key.max_err + switch_err(&key));
		ASSERT_OK(pvda_glwe_normalize(key.be, &ct->v, &ct->v));
		ASSERT_OK(pvda_glwe_automorphism(key.be, &ct->v, &ct->v, kp));
		pvda_test_automorphism(expected, m, p * q);
		pvda_test_key_check(&key, &ct->v, expected, key.max_err + 2 * switch_err(&key));

		pvda_autokey_free(kq);
		pvda_autokey_free(kp);
		pvda_glwe_free(ct);
		pvda_tnx_free(expected);
		pvda_tnx_free(m);
		pvda_test_key_free(&key);
	}
}

PVDA_TEST(expand_properties, coefficients_are_extracted)
{
	for (int t = 0; t < DRAWS; ++t)
	{
		PvdaTestKey key       = rand_row_key(12);
		const uint64_t nn     = key.params.nn;
		const uint64_t n      = pvda_test_rand_range(1, nn < 16 ? nn : 16);
		const uint64_t levels = pvdai_u64_get_log2_ceil(n);
		PvdaAutokeySet* keys  = pvda_autokey_set_new(2 * nn);
		PvdaTnx* m            = rand_message(nn);
		PvdaTnx* expected     = pvda_tnx_new(nn);
		PVDA_ASSERT(keys && expected);
		for (uint64_t i = 0; i < levels; ++i)
			ASSERT_OK(pvda_autokey_set_add(keys, new_autokey(&key, (int64_t)(nn >> i) + 1)));
		for (uint64_t i = n; i < nn; ++i) m->ptr[i] = 0;
		PvdaGlwe* ct = pvda_test_key_encrypt(&key, m);
		PvdaGlwe* res[16];
		PvdaGlweView views[16];
		for (uint64_t r = 0; r < n; ++r)
		{
			res[r] = pvda_glwe_new(key.be, &key.params);
			PVDA_ASSERT(res[r] != NULL);
			views[r] = res[r]->v;
		}
		// Each level doubles the error and adds the one of an automorphism
		const double err = ldexp(key.max_err + (double)levels * switch_err(&key), (int)levels);

		ASSERT_OK(pvda_glwe_expand(key.be, views, n, &ct->v, keys));
		for (uint64_t r = 0; r < n; ++r)
		{
			expected->ptr[0] = m->ptr[r] << levels;
			pvda_test_key_check(&key, &views[r], expected, err);
		}
		const uint64_t pos = pvda_test_rand_range(0, n - 1);
		ASSERT_OK(pvda_glwe_trace(key.be, &ct->v, &ct->v, n, pos, keys));
		expected->ptr[0] = m->ptr[pos] << levels;
		pvda_test_key_check(&key, &ct->v, expected, err);

		for (uint64_t r = 0; r < n; ++r) pvda_glwe_free(res[r]);
		pvda_glwe_free(ct);
		pvda_autokey_set_free(keys);
		pvda_tnx_free(expected);
		pvda_tnx_free(m);
		pvda_test_key_free(&key);
	}
}
