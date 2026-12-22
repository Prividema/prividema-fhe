#include <math.h>
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#include "adapter/backend_internal.h"
#include "common/log_internal.h"
#include "common/math_internal.h"
#include "pvda/common/status.h"
#include "pvda/ggsw/expand.h"
#include "pvda/ggsw/gadget.h"
#include "pvda/ggsw/ggsw.h"
#include "pvda/ggsw/key.h"
#include "pvda/ggsw/params.h"
#include "pvda/glwe/dft.h"
#include "pvda/glwe/glwe.h"
#include "pvda/glwe/sk.h"
#include "pvda/poly/biv.h"
#include "pvda/poly/sample.h"
#include "pvda/poly/univ.h"
#include "pvda_test.h"
#include "test_utils.h"

// Tests of the GGSW and gadget layer not covered elsewhere: gadget rows, encryption checks, external product paths,
// automorphism key sets, keyswitching key allocation, single prepared gadget expansion.
//
// Parameters: N = 256, k = 2, K = 12, 12 limbs (4 per polynomial). GGSW rows of that layout, decomposing a GLWE of
// the same layout (12 rows). Normal noise of stdev 2^-40.

#define CN      256
#define CK      2
#define CKAPPA  12
#define C_LIMBS 12

typedef struct
{
	PvdaBackend* module;
	PvdaGlweParams params_glwe;
	PvdaNoise noise;
	PvdaGgswParams params_ggsw;
	PvdaGlweSk* sk;
	PvdaGlweSkPrep* sk_prep;
} Ctx;

/** @brief Initializes c. */
static void ctx_init(Ctx* c)
{
	c->module = pvda_test_backend(CN);
	PvdaSeed seed;
	for (int i = 0; i < PVDA_SEED_BYTES; ++i) seed.bytes[i] = (uint8_t)(11 * i + 3);
	pvda_test_set_rng(PVDA_RNG_CPU, &seed);
	c->params_glwe = pvda_test_glwe_params(CN, CK, CKAPPA, C_LIMBS);
	c->noise       = (PvdaNoise){PVDA_NOISE_NORMAL, ldexp(1.0, -40)};
	PVDA_ASSERT(pvda_ggsw_params_init(&c->params_ggsw, &c->params_glwe, &c->params_glwe) == 0);
	c->sk      = pvda_glwe_sk_new(&c->params_glwe);
	c->sk_prep = pvda_glwe_sk_prep_new(c->module, &c->params_glwe);
	PVDA_ASSERT(pvda_glwe_sk_sample_ternary(pvda_test_rng(), c->sk) == 0);
	PVDA_ASSERT(pvda_glwe_sk_prepare(c->module, c->sk_prep, c->sk) == 0);
}

static void ctx_delete(Ctx* c)
{
	pvda_glwe_sk_prep_free(c->sk_prep);
	pvda_glwe_sk_free(c->sk);
	pvda_backend_free(c->module);
}

/** @brief Decrypts ct into TnX. */
static void decrypt_tnx(Ctx* c, const PvdaGlweView* ct, PvdaTnx* out)
{
	PvdaBiv* dec = pvda_biv_new(c->module, ct->params.nb_limbs_mask, ct->params.log2_base);
	PVDA_ASSERT(pvda_glwe_decrypt(c->module, &dec->v, c->sk_prep, ct) == 0);
	PVDA_ASSERT(pvda_biv_to_tnx(c->module, out, &dec->v, 0) == 0);
	pvda_biv_free(dec);
}

/** @brief Gadget params of nb_limbs rows of the layout of c. */
static PvdaGadgetParams gadget_params(const Ctx* c, uint64_t nb_limbs)
{
	PvdaGadgetParams g;
	PVDA_ASSERT(pvda_gadget_params_init(&g, &c->params_glwe, CKAPPA, nb_limbs) == 0);
	return g;
}

/** @brief 1 if the n values of p are 0. */
static int all_zero(const int64_t* p, uint64_t n)
{
	for (uint64_t i = 0; i < n; ++i)
		if (p[i]) return 0;
	return 1;
}

// =============================================
// |                                           |
// |                Gadget rows                |
// |                                           |
// =============================================

PVDA_TEST(gadget, new_is_zero_and_rows_tile_memory)
{
	Ctx c;
	ctx_init(&c);
	PvdaGadgetParams g = gadget_params(&c, 3);
	PvdaGadget* gad    = pvda_gadget_new(c.module, &g);
	PVDA_ASSERT(gad != NULL);
	PVDA_ASSERT(gad->backend == c.module);
	uint64_t row_coefs = c.params_glwe.nb_limbs * c.params_glwe.nn;
	PVDA_ASSERT(all_zero(pvda_test_gadget_coefs(gad), 3 * row_coefs));
	for (uint64_t i = 0; i < 3; ++i)
	{
		PvdaGlweView v = pvda_gadget_get_row(gad, i);
		PVDA_ASSERT(pvda_glwe_params_is_equal(&v.params, &c.params_glwe));
		PVDA_ASSERT(v.backend == c.module);
		PVDA_ASSERT(PVDA_EQ(ptr, v.ptr, gad->ptr + i * row_coefs));
	}
	PVDA_ASSERT(pvda_gadget_get_row(gad, 3).ptr == NULL);

	PvdaGlweParams p512 = pvda_test_glwe_params(512, CK, CKAPPA, C_LIMBS);
	PvdaGadgetParams g512;
	PVDA_ASSERT(pvda_gadget_params_init(&g512, &p512, CKAPPA, 3) == 0);
	PVDA_ASSERT(pvda_gadget_new(c.module, &g512) == NULL);
	PVDA_ASSERT(pvda_gadget_prep_new(c.module, &g512) == NULL);

	pvda_gadget_free(gad);
	pvda_gadget_free(NULL);
	pvda_gadget_prep_free(NULL);
	ctx_delete(&c);
}

// =============================================
// |                                           |
// |             Encryption checks             |
// |                                           |
// =============================================

PVDA_TEST(ggsw_encrypt, rejects_other_backend_and_short_key)
{
	Ctx c;
	ctx_init(&c);
	PvdaBackend* other = pvda_test_backend(CN);
	PvdaGgsw* ggsw     = pvda_ggsw_new(other, &c.params_ggsw);
	PvdaZnx* m         = pvda_znx_new(c.params_glwe.nn);
	memset(m->ptr, 0, m->nn * sizeof(*m->ptr));
	PVDA_ASSERT(PVDA_EQ(int, pvda_ggsw_encrypt(c.module, pvda_test_rng(), ggsw, c.sk_prep, m, &c.noise),
	                    PVDA_STATUS_INVALID_ARGUMENT));

	PvdaGlweParams k1  = pvda_test_glwe_params(CN, 1, CKAPPA, 8);
	PvdaGlweSk* sk1    = pvda_glwe_sk_new(&k1);
	PvdaGlweSkPrep* s1 = pvda_glwe_sk_prep_new(c.module, &k1);
	PVDA_ASSERT(pvda_glwe_sk_prepare(c.module, s1, sk1) == 0);
	PvdaGgsw* mine = pvda_ggsw_new(c.module, &c.params_ggsw);
	PVDA_ASSERT(pvda_ggsw_encrypt(c.module, pvda_test_rng(), mine, s1, m, &c.noise) != PVDA_STATUS_OK);

	pvda_ggsw_free(mine);
	pvda_glwe_sk_prep_free(s1);
	pvda_glwe_sk_free(sk1);
	pvda_znx_free(m);
	pvda_ggsw_free(ggsw);
	pvda_backend_free(other);
	ctx_delete(&c);
}

// =============================================
// |                                           |
// |          External product paths           |
// |                                           |
// =============================================

PVDA_TEST(ggsw_external_product, coef_and_dft_outputs_match)
{
	Ctx c;
	ctx_init(&c);
	PvdaGgsw* ggsw       = pvda_ggsw_new(c.module, &c.params_ggsw);
	PvdaGgswPrep* prep   = pvda_ggsw_prep_new(c.module, &c.params_ggsw);
	PvdaGlwe* ct         = pvda_glwe_new(c.module, &c.params_glwe);
	PvdaGlwe* r_prep     = pvda_glwe_new(c.module, &c.params_glwe);
	PvdaGlwe* r_from_dft = pvda_glwe_new(c.module, &c.params_glwe);
	PvdaGlweDft* r_dft   = pvda_glwe_dft_new(c.module, &c.params_glwe);
	PvdaZnx* u           = pvda_znx_new(c.params_glwe.nn);
	PvdaTnx* m           = &(PvdaTnx){.nn = CN, .ptr = (uint64_t[CN]){0}};
	PvdaTnx* got         = &(PvdaTnx){.nn = CN, .ptr = (uint64_t[CN]){0}};
	PvdaTnx* expected    = &(PvdaTnx){.nn = CN, .ptr = (uint64_t[CN]){0}};
	PVDA_ASSERT(prep != NULL);

	// u = X^5 - 2: u * m is easy to compute exactly on the torus
	memset(u->ptr, 0, u->nn * sizeof(*u->ptr));
	u->ptr[0] = -2;
	u->ptr[5] = 1;
	PVDA_ASSERT(pvda_tnx_sample_uniform(pvda_test_rng(), m) == 0);
	for (int p = 0; p < CN; ++p) expected->ptr[p] = -2 * m->ptr[p] + (p >= 5 ? m->ptr[p - 5] : -m->ptr[p - 5 + CN]);

	PVDA_ASSERT(pvda_ggsw_encrypt(c.module, pvda_test_rng(), ggsw, c.sk_prep, u, &c.noise) == 0);
	PVDA_ASSERT(PVDA_EQ(int, pvda_ggsw_prepare(c.module, prep, ggsw), 0));
	PVDA_ASSERT(pvda_test_glwe_encrypt_tnx(c.module, &ct->v, c.sk_prep, m, &c.noise) == 0);

	PVDA_ASSERT(PVDA_EQ(int, pvda_glwe_external_product(c.module, &r_prep->v, &ct->v, prep), 0));
	PVDA_ASSERT(PVDA_EQ(int, pvda_glwe_external_product_to_dft(c.module, r_dft, &ct->v, prep), 0));
	PVDA_ASSERT(PVDA_EQ(int, pvda_glwe_dft_to_coef(c.module, &r_from_dft->v, r_dft), 0));
	PVDA_ASSERT(pvda_test_glwe_is_equal(&r_prep->v, &r_from_dft->v));

	// It decrypts to u * m (noise: 12 rows * N coefficients * 2^11 digits * 2^-40 ~ 2^-23)
	PVDA_ASSERT(pvda_glwe_normalize(c.module, &r_prep->v, &r_prep->v) == 0);
	decrypt_tnx(&c, &r_prep->v, got);
	for (int p = 0; p < CN; ++p)
		PVDA_ASSERT_MSG(PVDA_LT(u64, pvdai_tnx_get_torus_distance(got->ptr[p], expected->ptr[p]), UINT64_C(1) << 46),
		                "coef %d", p);

	pvda_znx_free(u);
	pvda_glwe_dft_free(r_dft);
	pvda_glwe_free(r_from_dft);
	pvda_glwe_free(r_prep);
	pvda_glwe_free(ct);
	pvda_ggsw_prep_free(prep);
	pvda_ggsw_free(ggsw);
	ctx_delete(&c);
}

// =============================================
// |                                           |
// |          Automorphism key sets            |
// |                                           |
// =============================================

PVDA_TEST(autokey_set, add_get_replace_free)
{
	Ctx c;
	ctx_init(&c);
	PvdaGadgetParams g  = gadget_params(&c, 2);
	PvdaAutokeySet* set = pvda_autokey_set_new(4);
	PVDA_ASSERT(set != NULL);
	PVDA_ASSERT(PVDA_EQ(u64, set->size, 4));
	for (int64_t p = -1; p < 5; ++p) PVDA_ASSERT(pvda_autokey_set_get(set, p) == NULL);

	PvdaAutokey* k1 = pvda_autokey_new(c.module, &g);
	PvdaAutokey* k2 = pvda_autokey_new(c.module, &g);
	PVDA_ASSERT(k1 != NULL && k2 != NULL);
	PVDA_ASSERT(PVDA_EQ(i64, k1->p, 0));
	PVDA_ASSERT(k1->ksk != NULL);
	PVDA_ASSERT(pvda_gadget_params_is_equal(&k1->ksk->params, &g));

	// A key that is not generated has p = 0, outside the set: the caller keeps it
	PVDA_ASSERT(PVDA_EQ(int, pvda_autokey_set_add(set, k1), PVDA_STATUS_INVALID_ARGUMENT));
	k1->p = 1;
	k2->p = 1;
	PVDA_ASSERT(PVDA_EQ(int, pvda_autokey_set_add(set, k1), 0));
	PVDA_ASSERT(pvda_autokey_set_get(set, 1) == k1);
	// Adding the same key again keeps it, adding another frees the previous one
	PVDA_ASSERT(PVDA_EQ(int, pvda_autokey_set_add(set, k1), 0));
	PVDA_ASSERT(PVDA_EQ(int, pvda_autokey_set_add(set, k2), 0));
	PVDA_ASSERT(pvda_autokey_set_get(set, 1) == k2);

	PvdaAutokey* k3 = pvda_autokey_new(c.module, &g);
	k3->p           = 4;
	PVDA_ASSERT(PVDA_EQ(int, pvda_autokey_set_add(set, k3), PVDA_STATUS_INVALID_ARGUMENT));
	k3->p = 3;
	PVDA_ASSERT(PVDA_EQ(int, pvda_autokey_set_add(set, k3), 0));
	PVDA_ASSERT(pvda_autokey_set_get(set, 3) == k3);

	pvda_autokey_set_free(set);
	pvda_autokey_set_free(pvda_autokey_set_new(0));
	pvda_autokey_set_free(NULL);
	pvda_autokey_free(NULL);
	ctx_delete(&c);
}

PVDA_TEST(ksk, allocation)
{
	Ctx c;
	ctx_init(&c);
	PvdaGadgetParams g = gadget_params(&c, 2);
	PvdaKsk* ksk       = pvda_ksk_new(c.module, &g);
	PVDA_ASSERT(ksk != NULL);
	PVDA_ASSERT(pvda_gadget_params_is_equal(&ksk->params, &g));
	PVDA_ASSERT(PVDA_EQ(u64, ksk->k, CK));
	for (int i = 0; i < CK; ++i) PVDA_ASSERT(ksk->gadgets[i] != NULL);
	pvda_ksk_free(ksk);
	pvda_ksk_free(NULL);
	ctx_delete(&c);
}

// =============================================
// |                                           |
// |      Single prepared gadget expansion     |
// |                                           |
// =============================================

PVDA_TEST(gadget_expand, prepared_single_matches_separate_gadgets)
{
	// k = 1 (trace expansion keys), N = 256, K = 19, 30 limbs; gadgets of 2 rows
	PvdaBackend* module = pvda_test_backend(256);
	PvdaSeed seed       = {{1, 2, 3}};
	pvda_test_set_rng(PVDA_RNG_CPU, &seed);
	PvdaGlweParams params_glwe_val    = pvda_test_glwe_params(256, 1, 19, 30);
	const PvdaGlweParams* params_glwe = &params_glwe_val;
	PvdaNoise noise                   = {PVDA_NOISE_UNIFORM_POW2, 0};
	PvdaGadgetParams g;
	PVDA_ASSERT(pvda_gadget_params_init(&g, params_glwe, 19, 2) == 0);
	PvdaGlweSk* sk          = pvda_glwe_sk_new(params_glwe);
	PvdaGlweSkPrep* sk_prep = pvda_glwe_sk_prep_new(module, params_glwe);
	PVDA_ASSERT(pvda_glwe_sk_sample_binary(pvda_test_rng(), sk) == 0);
	PVDA_ASSERT(pvda_glwe_sk_prepare(module, sk_prep, sk) == 0);

	PvdaAutokeySet* keys = pvda_autokey_set_new(2 * 256);
	for (uint64_t i = 1; (1ULL << i) <= 256; ++i)
	{
		int64_t p        = 256 / (1LL << (i - 1)) + 1;
		PvdaAutokey* key = pvda_autokey_new(module, &g);
		PVDA_ASSERT(PVDA_EQ(int, pvda_autokey_keygen(module, pvda_test_rng(), key, sk_prep, p, &noise), 0));
		PVDA_ASSERT(pvda_autokey_set_add(keys, key) == 0);
	}

	enum { BUND = 3 };
	PvdaZnx* m   = pvda_znx_new(params_glwe->nn);
	PvdaGlwe* ct = pvda_glwe_new(module, params_glwe);
	memset(m->ptr, 0, m->nn * sizeof(*m->ptr));
	m->ptr[0] = 1, m->ptr[1] = -1, m->ptr[2] = 1;
	PVDA_ASSERT(pvda_gadget_encrypt_packed(module, pvda_test_rng(), &ct->v, &g, sk_prep, m, BUND, &noise) == 0);

	// Separate gadgets, prepared one by one, and one prepared gadget of BUND * 2 rows
	PvdaGadget* sep[BUND]          = {0};
	PvdaGadgetPrep* sep_prep[BUND] = {0};
	for (int r = 0; r < BUND; ++r)
	{
		sep[r]      = pvda_gadget_new(module, &g);
		sep_prep[r] = pvda_gadget_prep_new(module, &g);
	}
	PVDA_ASSERT(PVDA_EQ(int, pvda_gadget_expand(module, sep, BUND, &ct->v, keys), 0));
	for (int r = 0; r < BUND; ++r) PVDA_ASSERT(pvda_gadget_prepare(module, sep_prep[r], sep[r]) == 0);
	PvdaGadgetParams big_params;
	PVDA_ASSERT(pvda_gadget_params_init(&big_params, params_glwe, 19, BUND * 2) == 0);
	PvdaGadgetPrep* single = pvda_gadget_prep_new(module, &big_params);
	PVDA_ASSERT(PVDA_EQ(int, pvda_gadget_prep_expand(module, single, BUND, &ct->v, keys), 0));
	PvdaGadgetParams odd_params;
	PVDA_ASSERT(pvda_gadget_params_init(&odd_params, params_glwe, 19, BUND * 2 + 1) == 0);
	PvdaGadgetPrep* odd = pvda_gadget_prep_new(module, &odd_params);
	PVDA_ASSERT(PVDA_EQ(int, pvda_gadget_prep_expand(module, odd, BUND, &ct->v, keys), PVDA_STATUS_INVALID_ARGUMENT));

	// A gadget product with a vector that is non-zero only on block r selects gadget r
	PvdaBiv* a_small = pvda_biv_new(module, 2, params_glwe->log2_base);
	PvdaBiv* a_big   = pvda_biv_new(module, BUND * 2, params_glwe->log2_base);
	PvdaGlwe* r1     = pvda_glwe_new(module, params_glwe);
	PvdaGlwe* r2     = pvda_glwe_new(module, params_glwe);
	PVDA_ASSERT(pvda_biv_sample_uniform_pow2(module, pvda_test_rng(), &a_small->v, 19) == 0);
	for (int r = 0; r < BUND; ++r)
	{
		int64_t* block = pvda_test_alloc(BUND * 2 * 256 * sizeof(int64_t));
		memcpy(block + r * 2 * 256, pvda_test_biv_coefs(&a_small->v), 2 * 256 * sizeof(int64_t));
		PVDA_ASSERT(pvda_biv_load(module, &a_big->v, block) == 0);
		PVDA_ASSERT(PVDA_EQ(int, pvda_biv_gadget_product(module, &r1->v, &a_small->v, sep_prep[r]), 0));
		PVDA_ASSERT(PVDA_EQ(int, pvda_biv_gadget_product(module, &r2->v, &a_big->v, single), 0));
		PVDA_ASSERT_MSG(pvda_test_glwe_is_equal(&r1->v, &r2->v), "gadget %d", r);
	}

	pvda_glwe_free(r2);
	pvda_glwe_free(r1);
	pvda_biv_free(a_big);
	pvda_biv_free(a_small);
	pvda_gadget_prep_free(odd);
	pvda_gadget_prep_free(single);
	for (int r = 0; r < BUND; ++r)
	{
		pvda_gadget_free(sep[r]);
		pvda_gadget_prep_free(sep_prep[r]);
	}
	pvda_glwe_free(ct);
	pvda_znx_free(m);
	pvda_autokey_set_free(keys);
	pvda_glwe_sk_prep_free(sk_prep);
	pvda_glwe_sk_free(sk);
	pvda_backend_free(module);
}

// =============================================
// |                                           |
// |          Invalid layouts and keys         |
// |                                           |
// =============================================

PVDA_TEST(ggsw_params, constructors_reject_invalid_layouts)
{
	Ctx c;
	ctx_init(&c);

	// A GLWE layout with inconsistent limb counts
	PvdaGlweParams bad_glwe = c.params_glwe;
	bad_glwe.nb_limbs_mask += 1;
	PVDA_ASSERT(pvda_glwe_new(c.module, &bad_glwe) == NULL);
	PVDA_ASSERT(pvda_glwe_dft_new(c.module, &bad_glwe) == NULL);

	// in.k > row.k, built without pvda_ggsw_params_init
	PvdaGgswParams bad_ggsw = {.in = pvda_test_glwe_params(CN, 3, CKAPPA, 12), .row = c.params_glwe};
	PVDA_ASSERT(pvda_ggsw_new(c.module, &bad_ggsw) == NULL);
	PVDA_ASSERT(pvda_ggsw_prep_new(c.module, &bad_ggsw) == NULL);
	PVDA_ASSERT(pvda_ggsw_ksk_new(c.module, &bad_ggsw) == NULL);

	// No rows
	PvdaGadgetParams bad_gadget = gadget_params(&c, 2);
	bad_gadget.nb_limbs         = 0;
	PVDA_ASSERT(pvda_gadget_new(c.module, &bad_gadget) == NULL);
	PVDA_ASSERT(pvda_gadget_prep_new(c.module, &bad_gadget) == NULL);
	PVDA_ASSERT(pvda_ksk_new(c.module, &bad_gadget) == NULL);
	PVDA_ASSERT(pvda_autokey_new(c.module, &bad_gadget) == NULL);

	PvdaGlwe* ct = pvda_glwe_new(c.module, &c.params_glwe);
	PvdaZnx* m   = pvda_znx_new(CN);
	memset(m->ptr, 0, m->nn * sizeof(*m->ptr));
	PVDA_ASSERT(PVDA_EQ(
	    int, pvda_gadget_encrypt_packed(c.module, pvda_test_rng(), &ct->v, &bad_gadget, c.sk_prep, m, 1, &c.noise),
	    PVDA_STATUS_INVALID_ARGUMENT));

	// d = 0, and d * nb_limbs > N
	PvdaGadgetParams g = gadget_params(&c, 2);
	PVDA_ASSERT(PVDA_EQ(int,
	                    pvda_gadget_encrypt_packed(c.module, pvda_test_rng(), &ct->v, &g, c.sk_prep, m, 0, &c.noise),
	                    PVDA_STATUS_INVALID_ARGUMENT));
	PVDA_ASSERT(PVDA_EQ(
	    int, pvda_gadget_encrypt_packed(c.module, pvda_test_rng(), &ct->v, &g, c.sk_prep, m, CN / 2 + 1, &c.noise),
	    PVDA_STATUS_INVALID_ARGUMENT));

	pvda_znx_free(m);
	pvda_glwe_free(ct);
	ctx_delete(&c);
}

PVDA_TEST(ggsw_encrypt, rejects_a_key_of_another_ring)
{
	Ctx c;
	ctx_init(&c);
	PvdaBackend* small    = pvda_test_backend(CN / 2);
	PvdaGlweParams p_half = pvda_test_glwe_params(CN / 2, CK, CKAPPA, C_LIMBS);
	PvdaGlweSk* sk        = pvda_glwe_sk_new(&p_half);
	PvdaGlweSkPrep* sk_p  = pvda_glwe_sk_prep_new(small, &p_half);
	PVDA_ASSERT(pvda_glwe_sk_prepare(small, sk_p, sk) == 0);
	PvdaGgsw* ggsw     = pvda_ggsw_new(c.module, &c.params_ggsw);
	PvdaGadgetParams g = gadget_params(&c, 2);
	PvdaGadget* gad    = pvda_gadget_new(c.module, &g);
	PvdaZnx* m         = pvda_znx_new(CN);
	memset(m->ptr, 0, m->nn * sizeof(*m->ptr));

	PVDA_ASSERT(
	    PVDA_EQ(int, pvda_ggsw_encrypt(c.module, pvda_test_rng(), ggsw, sk_p, m, &c.noise), PVDA_STATUS_SIZE_MISMATCH));
	PVDA_ASSERT(PVDA_EQ(int, pvda_gadget_encrypt(c.module, pvda_test_rng(), gad, sk_p, m, &c.noise),
	                    PVDA_STATUS_SIZE_MISMATCH));

	PvdaKsk* ksk = pvda_ksk_new(c.module, &g);
	PVDA_ASSERT(PVDA_EQ(int, pvda_ksk_keygen(c.module, pvda_test_rng(), ksk, c.sk_prep, sk_p, &c.noise),
	                    PVDA_STATUS_SIZE_MISMATCH));
	PVDA_ASSERT(PVDA_EQ(int, pvda_ksk_keygen(c.module, pvda_test_rng(), ksk, sk_p, c.sk_prep, &c.noise),
	                    PVDA_STATUS_SIZE_MISMATCH));
	PvdaAutokey* key = pvda_autokey_new(c.module, &g);
	PVDA_ASSERT(PVDA_EQ(int, pvda_autokey_keygen(c.module, pvda_test_rng(), key, sk_p, 5, &c.noise),
	                    PVDA_STATUS_SIZE_MISMATCH));
	PVDA_ASSERT(PVDA_EQ(i64, key->p, 0));
	PvdaGgswKsk* gk = pvda_ggsw_ksk_new(c.module, &c.params_ggsw);
	PVDA_ASSERT(
	    PVDA_EQ(int, pvda_ggsw_ksk_keygen(c.module, pvda_test_rng(), gk, sk_p, &c.noise), PVDA_STATUS_SIZE_MISMATCH));
	PvdaGlwe* ct = pvda_glwe_new(c.module, &c.params_glwe);
	PVDA_ASSERT(PVDA_EQ(int, pvda_gadget_encrypt_packed(c.module, pvda_test_rng(), &ct->v, &g, sk_p, m, 1, &c.noise),
	                    PVDA_STATUS_SIZE_MISMATCH));
	PvdaGlweParams k1   = pvda_test_glwe_params(CN, 1, CKAPPA, 8);
	PvdaGlweSk* sk1     = pvda_glwe_sk_new(&k1);
	PvdaGlweSkPrep* s1p = pvda_glwe_sk_prep_new(c.module, &k1);
	PVDA_ASSERT(pvda_glwe_sk_prepare(c.module, s1p, sk1) == 0);
	PVDA_ASSERT(PVDA_EQ(int, pvda_ksk_keygen(c.module, pvda_test_rng(), ksk, c.sk_prep, s1p, &c.noise),
	                    PVDA_STATUS_SIZE_MISMATCH));

	pvda_glwe_free(ct);
	pvda_ggsw_ksk_free(gk);
	pvda_autokey_free(key);
	pvda_ksk_free(ksk);
	pvda_glwe_sk_prep_free(s1p);
	pvda_glwe_sk_free(sk1);
	pvda_znx_free(m);
	pvda_gadget_free(gad);
	pvda_ggsw_free(ggsw);
	pvda_glwe_sk_prep_free(sk_p);
	pvda_glwe_sk_free(sk);
	pvda_backend_free(small);
	ctx_delete(&c);
}

// =============================================
// |                                           |
// |     Aliasing and regenerated set keys     |
// |                                           |
// =============================================

PVDA_TEST(glwe_key_operations, aliased_output_matches)
{
	Ctx c;
	ctx_init(&c);
	PvdaGadgetParams g = gadget_params(&c, 3);
	PvdaGlwe* ct       = pvda_glwe_new(c.module, &c.params_glwe);
	PvdaGlwe* ref      = pvda_glwe_new(c.module, &c.params_glwe);
	PvdaGlwe* alias    = pvda_glwe_new(c.module, &c.params_glwe);
	PvdaTnx* m         = &(PvdaTnx){.nn = CN, .ptr = (uint64_t[CN]){0}};
	PVDA_ASSERT(pvda_tnx_sample_uniform(pvda_test_rng(), m) == 0);
	PVDA_ASSERT(pvda_test_glwe_encrypt_tnx(c.module, &ct->v, c.sk_prep, m, &c.noise) == 0);

	// Automorphism
	PvdaAutokey* key = pvda_autokey_new(c.module, &g);
	PVDA_ASSERT(pvda_autokey_keygen(c.module, pvda_test_rng(), key, c.sk_prep, 5, &c.noise) == 0);
	PVDA_ASSERT(pvda_glwe_automorphism(c.module, &ref->v, &ct->v, key) == 0);
	PVDA_ASSERT(pvda_glwe_copy(c.module, &alias->v, &ct->v) == 0);
	PVDA_ASSERT(pvda_glwe_automorphism(c.module, &alias->v, &alias->v, key) == 0);
	PVDA_ASSERT(pvda_test_glwe_is_equal(&ref->v, &alias->v));

	// Keyswitch to a second key
	PvdaGlweSk* sk2      = pvda_glwe_sk_new(&c.params_glwe);
	PvdaGlweSkPrep* sk2p = pvda_glwe_sk_prep_new(c.module, &c.params_glwe);
	PVDA_ASSERT(pvda_glwe_sk_sample_ternary(pvda_test_rng(), sk2) == 0);
	PVDA_ASSERT(pvda_glwe_sk_prepare(c.module, sk2p, sk2) == 0);
	PvdaKsk* ksk = pvda_ksk_new(c.module, &g);
	PVDA_ASSERT(pvda_ksk_keygen(c.module, pvda_test_rng(), ksk, sk2p, c.sk_prep, &c.noise) == 0);
	PVDA_ASSERT(pvda_glwe_keyswitch(c.module, &ref->v, &ct->v, ksk) == 0);
	PVDA_ASSERT(pvda_glwe_copy(c.module, &alias->v, &ct->v) == 0);
	PVDA_ASSERT(pvda_glwe_keyswitch(c.module, &alias->v, &alias->v, ksk) == 0);
	PVDA_ASSERT(pvda_test_glwe_is_equal(&ref->v, &alias->v));

	// External product
	PvdaGgsw* ggsw     = pvda_ggsw_new(c.module, &c.params_ggsw);
	PvdaGgswPrep* prep = pvda_ggsw_prep_new(c.module, &c.params_ggsw);
	PvdaZnx* u         = pvda_znx_new(CN);
	memset(u->ptr, 0, u->nn * sizeof(*u->ptr));
	u->ptr[3] = 1;
	PVDA_ASSERT(pvda_ggsw_encrypt(c.module, pvda_test_rng(), ggsw, c.sk_prep, u, &c.noise) == 0);
	PVDA_ASSERT(pvda_ggsw_prepare(c.module, prep, ggsw) == 0);
	PVDA_ASSERT(pvda_glwe_external_product(c.module, &ref->v, &ct->v, prep) == 0);
	PVDA_ASSERT(pvda_glwe_copy(c.module, &alias->v, &ct->v) == 0);
	PVDA_ASSERT(pvda_glwe_external_product(c.module, &alias->v, &alias->v, prep) == 0);
	PVDA_ASSERT(pvda_test_glwe_is_equal(&ref->v, &alias->v));

	// A gadget product needs the base of the gadget
	PvdaGadgetPrep* gp = pvda_gadget_prep_new(c.module, &g);
	PvdaBiv* other     = pvda_biv_new(c.module, 3, CKAPPA + 1);
	PVDA_ASSERT(PVDA_EQ(int, pvda_biv_gadget_product(c.module, &ref->v, &other->v, gp), PVDA_STATUS_INVALID_ARGUMENT));

	pvda_biv_free(other);
	pvda_gadget_prep_free(gp);
	pvda_znx_free(u);
	pvda_ggsw_prep_free(prep);
	pvda_ggsw_free(ggsw);
	pvda_ksk_free(ksk);
	pvda_glwe_sk_prep_free(sk2p);
	pvda_glwe_sk_free(sk2);
	pvda_autokey_free(key);
	pvda_glwe_free(alias);
	pvda_glwe_free(ref);
	pvda_glwe_free(ct);
	ctx_delete(&c);
}

PVDA_TEST(ggsw_arith, aliased_outputs)
{
	Ctx c;
	ctx_init(&c);
	const size_t bytes   = c.params_ggsw.in.nb_limbs * C_LIMBS * CN * sizeof(int64_t);
	const PvdaZnxPrep* u = pvda_glwe_sk_prep_get_poly(c.sk_prep, 0);
	PvdaGgsw* a          = pvda_ggsw_new(c.module, &c.params_ggsw);
	PvdaGgsw* ref        = pvda_ggsw_new(c.module, &c.params_ggsw);
	PvdaZnx* m           = pvda_znx_new(CN);
	PVDA_ASSERT(pvda_znx_sample_binary(pvda_test_rng(), m) == 0);
	PVDA_ASSERT(pvda_ggsw_encrypt(c.module, pvda_test_rng(), a, c.sk_prep, m, &c.noise) == 0);

	PVDA_ASSERT(pvda_ggsw_add(c.module, ref, a, a) == 0);
	PVDA_ASSERT(pvda_ggsw_add(c.module, a, a, a) == 0);
	PVDA_ASSERT(memcmp(pvda_test_ggsw_coefs(ref), pvda_test_ggsw_coefs(a), bytes) == 0);
	PVDA_ASSERT(pvda_ggsw_mul_poly(c.module, ref, a, u) == 0);
	PVDA_ASSERT(pvda_ggsw_mul_poly(c.module, a, a, u) == 0);
	PVDA_ASSERT(memcmp(pvda_test_ggsw_coefs(ref), pvda_test_ggsw_coefs(a), bytes) == 0);
	PVDA_ASSERT(pvda_ggsw_normalize(c.module, ref, a) == 0);
	PVDA_ASSERT(pvda_ggsw_normalize(c.module, a, a) == 0);
	PVDA_ASSERT(memcmp(pvda_test_ggsw_coefs(ref), pvda_test_ggsw_coefs(a), bytes) == 0);

	pvda_znx_free(m);
	pvda_ggsw_free(ref);
	pvda_ggsw_free(a);
	ctx_delete(&c);
}

PVDA_TEST(glwe_expand, input_is_an_output)
{
	Ctx c;
	ctx_init(&c);
	PvdaGadgetParams g   = gadget_params(&c, 3);
	PvdaAutokeySet* keys = pvda_autokey_set_new(2 * CN);
	for (int64_t p = CN + 1; p > CN / 2; p = (p - 1) / 2 + 1)
	{
		PvdaAutokey* key = pvda_autokey_new(c.module, &g);
		PVDA_ASSERT(pvda_autokey_keygen(c.module, pvda_test_rng(), key, c.sk_prep, p, &c.noise) == 0);
		PVDA_ASSERT(pvda_autokey_set_add(keys, key) == 0);
	}
	PvdaGlwe* a = pvda_glwe_new(c.module, &c.params_glwe);
	PvdaGlwe *ref[3], *out[3];
	PvdaGlweView ref_v[3], out_v[3];
	PvdaTnx* m = pvda_tnx_new(CN);
	PVDA_ASSERT(pvda_tnx_sample_uniform(pvda_test_rng(), m) == 0);
	PVDA_ASSERT(pvda_test_glwe_encrypt_tnx(c.module, &a->v, c.sk_prep, m, &c.noise) == 0);
	for (int i = 0; i < 3; ++i)
	{
		ref[i]   = pvda_glwe_new(c.module, &c.params_glwe);
		out[i]   = pvda_glwe_new(c.module, &c.params_glwe);
		ref_v[i] = ref[i]->v;
		out_v[i] = out[i]->v;
	}

	PVDA_ASSERT(pvda_glwe_expand(c.module, ref_v, 3, &a->v, keys) == 0);
	for (int i = 0; i < 3; ++i)
	{
		PVDA_ASSERT(pvda_glwe_copy(c.module, &out_v[i], &a->v) == 0);
		PVDA_ASSERT(pvda_glwe_expand(c.module, out_v, 3, &out_v[i], keys) == 0);
		for (int j = 0; j < 3; ++j)
			PVDA_ASSERT_MSG(pvda_test_glwe_is_equal(&ref_v[j], &out_v[j]), "input %d, output %d", i, j);
	}

	PVDA_ASSERT(pvda_glwe_trace(c.module, &ref_v[0], &a->v, 4, 1, keys) == 0);
	PVDA_ASSERT(pvda_glwe_trace(c.module, &a->v, &a->v, 4, 1, keys) == 0);
	PVDA_ASSERT(pvda_test_glwe_is_equal(&ref_v[0], &a->v));

	for (int i = 0; i < 3; ++i)
	{
		pvda_glwe_free(out[i]);
		pvda_glwe_free(ref[i]);
	}
	pvda_tnx_free(m);
	pvda_glwe_free(a);
	pvda_autokey_set_free(keys);
	ctx_delete(&c);
}

PVDA_TEST(gadget_product, dft_input_is_not_the_output)
{
	Ctx c;
	ctx_init(&c);
	PvdaGadgetParams g = gadget_params(&c, 3);
	PvdaGadgetPrep* gp = pvda_gadget_prep_new(c.module, &g);
	PvdaGlweDft* res   = pvda_glwe_dft_new(c.module, &c.params_glwe);
	PVDA_ASSERT(PVDA_EQ(int, pvda_biv_dft_gadget_product(c.module, res, res->dft, gp), PVDA_STATUS_INVALID_ARGUMENT));
	pvda_glwe_dft_free(res);
	pvda_gadget_prep_free(gp);
	ctx_delete(&c);
}

PVDA_TEST(autokey_set, regenerated_key_moves)
{
	Ctx c;
	ctx_init(&c);
	PvdaGadgetParams g  = gadget_params(&c, 2);
	PvdaAutokeySet* set = pvda_autokey_set_new(8);
	PvdaAutokey* key    = pvda_autokey_new(c.module, &g);
	PVDA_ASSERT(pvda_autokey_keygen(c.module, pvda_test_rng(), key, c.sk_prep, 3, &c.noise) == 0);
	PVDA_ASSERT(pvda_autokey_set_add(set, key) == 0);

	PVDA_ASSERT(pvda_autokey_keygen(c.module, pvda_test_rng(), key, c.sk_prep, 5, &c.noise) == 0);
	PVDA_ASSERT(pvda_autokey_set_get(set, 3) == NULL);
	PVDA_ASSERT(pvda_autokey_set_get(set, 5) == NULL);
	PVDA_ASSERT(pvda_autokey_set_add(set, key) == 0);
	PVDA_ASSERT(PVDA_EQ(ptr, (const void*)pvda_autokey_set_get(set, 5), (const void*)key));
	PVDA_ASSERT(pvda_autokey_set_get(set, 3) == NULL);
	PVDA_ASSERT(set->keys[3] == NULL);

	// Regenerated outside the set: the set lets it go and the caller frees it
	PVDA_ASSERT(pvda_autokey_keygen(c.module, pvda_test_rng(), key, c.sk_prep, 9, &c.noise) == 0);
	PVDA_ASSERT(PVDA_EQ(int, pvda_autokey_set_add(set, key), PVDA_STATUS_INVALID_ARGUMENT));
	for (uint64_t i = 0; i < set->size; ++i) PVDA_ASSERT(set->keys[i] == NULL);
	pvda_autokey_free(key);

	pvda_autokey_set_free(set);
	ctx_delete(&c);
}

// =============================================
// |                                           |
// |        Expansion argument checks          |
// |                                           |
// =============================================

/** @brief A set of the automorphism keys of X -> X^(N/2^t + 1) for 2^t < N. */
static PvdaAutokeySet* all_autokeys(Ctx* c, const PvdaGadgetParams* g)
{
	PvdaAutokeySet* set = pvda_autokey_set_new(2 * CN);
	for (uint64_t t = 1; t < CN; t *= 2)
	{
		PvdaAutokey* key = pvda_autokey_new(c->module, g);
		PVDA_ASSERT(
		    pvda_autokey_keygen(c->module, pvda_test_rng(), key, c->sk_prep, (int64_t)(CN / t + 1), &c->noise) == 0);
		PVDA_ASSERT(pvda_autokey_set_add(set, key) == 0);
	}
	return set;
}

PVDA_TEST(ggsw_errors, operands_of_another_ring)
{
	Ctx c;
	ctx_init(&c);
	const PvdaBackend* be    = c.module;
	const PvdaGadgetParams g = gadget_params(&c, 3);
	PvdaAutokeySet* keys     = all_autokeys(&c, &g);
	PvdaKsk* ksk             = pvda_ksk_new(be, &g);
	PvdaGgswPrep* prep       = pvda_ggsw_prep_new(be, &c.params_ggsw);
	PvdaGgswKsk* gk          = pvda_ggsw_ksk_new(be, &c.params_ggsw);
	PvdaGadgetPrep* gp       = pvda_gadget_prep_new(be, &g);
	PvdaGadget* gad          = pvda_gadget_new(be, &g);
	PvdaGlweDft* dft         = pvda_glwe_dft_new(be, &c.params_glwe);
	PvdaGlwe* x              = pvda_glwe_new(be, &c.params_glwe);
	PvdaGlwe* y              = pvda_glwe_new(be, &c.params_glwe);
	const PvdaAutokey* key   = pvda_autokey_set_get(keys, CN + 1);
	PVDA_ASSERT(ksk && prep && gk && gp && gad && dft && x && y && key);

	// The same objects in a smaller ring
	enum { SMALL = 32 };
	PvdaBackend* other  = pvda_test_backend(SMALL);
	PvdaGlweParams p    = pvda_test_glwe_params(SMALL, CK, CKAPPA, C_LIMBS);
	PvdaGgswParams pg   = {0};
	PvdaGadgetParams pd = {0};
	PVDA_ASSERT(pvda_ggsw_params_init(&pg, &p, &p) == 0);
	PVDA_ASSERT(pvda_gadget_params_init(&pd, &p, CKAPPA, 3) == 0);
	PvdaGlwe* s          = pvda_glwe_new(other, &p);
	PvdaGlweDft* s_dft   = pvda_glwe_dft_new(other, &p);
	PvdaGgsw* s_ggsw     = pvda_ggsw_new(other, &pg);
	PvdaGgswPrep* s_prep = pvda_ggsw_prep_new(other, &pg);
	PvdaGadget* s_gad    = pvda_gadget_new(other, &pd);
	PvdaGadgetPrep* s_gp = pvda_gadget_prep_new(other, &pd);
	PVDA_ASSERT(s && s_dft && s_ggsw && s_prep && s_gad && s_gp);

#define ASSERT_MISMATCH(call) PVDA_ASSERT(PVDA_EQ(int, call, PVDA_STATUS_SIZE_MISMATCH))
	ASSERT_MISMATCH(pvda_glwe_coef_to_dft(be, s_dft, &x->v));
	ASSERT_MISMATCH(pvda_glwe_dft_to_coef(be, &x->v, s_dft));
	ASSERT_MISMATCH(pvda_glwe_external_product(be, &s->v, &x->v, prep));
	ASSERT_MISMATCH(pvda_glwe_external_product(be, &y->v, &s->v, prep));
	ASSERT_MISMATCH(pvda_glwe_external_product(be, &y->v, &x->v, s_prep));
	ASSERT_MISMATCH(pvda_glwe_external_product_to_dft(be, s_dft, &x->v, prep));
	ASSERT_MISMATCH(pvda_ggsw_prepare(be, prep, s_ggsw));
	ASSERT_MISMATCH(pvda_gadget_prepare(be, gp, s_gad));
	const PvdaBivView body = pvda_glwe_get_poly(&x->v, CK);
	ASSERT_MISMATCH(pvda_biv_gadget_product(be, &s->v, &body, gp));
	ASSERT_MISMATCH(pvda_biv_gadget_product(be, &y->v, &body, s_gp));
	ASSERT_MISMATCH(pvda_glwe_keyswitch(be, &s->v, &x->v, ksk));
	ASSERT_MISMATCH(pvda_glwe_keyswitch(be, &y->v, &s->v, ksk));
	ASSERT_MISMATCH(pvda_glwe_keyswitch(be, &s->v, &s->v, ksk));
	ASSERT_MISMATCH(pvda_glwe_automorphism(be, &s->v, &x->v, key));
	ASSERT_MISMATCH(pvda_glwe_automorphism(be, &y->v, &s->v, key));
	ASSERT_MISMATCH(pvda_glwe_automorphism(be, &s->v, &s->v, key));
	// More outputs than coefficients in the smaller ring
	PvdaGlweView outs[SMALL + 1];
	for (int i = 0; i <= SMALL; ++i) outs[i] = y->v;
	ASSERT_MISMATCH(pvda_glwe_expand(be, outs, SMALL + 1, &s->v, keys));
	ASSERT_MISMATCH(pvda_glwe_expand(be, &s->v, 1, &x->v, keys));
	ASSERT_MISMATCH(pvda_glwe_trace(be, &y->v, &s->v, SMALL + 1, 0, keys));
	ASSERT_MISMATCH(pvda_glwe_trace(be, &s->v, &x->v, 2, 0, keys));
	ASSERT_MISMATCH(pvda_gadget_expand(be, &s_gad, 1, &x->v, keys));
	ASSERT_MISMATCH(pvda_gadget_expand(be, &gad, 1, &s->v, keys));
	ASSERT_MISMATCH(pvda_gadget_prep_expand(be, s_gp, 1, &x->v, keys));
	ASSERT_MISMATCH(pvda_ggsw_expand(be, &s_ggsw, 1, &x->v, keys, gk));
	ASSERT_MISMATCH(pvda_ggsw_prep_expand(be, &s_prep, 1, &x->v, keys, gk));
	ASSERT_MISMATCH(pvda_ggsw_prep_expand(be, &prep, 1, &s->v, keys, gk));
#undef ASSERT_MISMATCH

	pvda_gadget_prep_free(s_gp);
	pvda_gadget_free(s_gad);
	pvda_ggsw_prep_free(s_prep);
	pvda_ggsw_free(s_ggsw);
	pvda_glwe_dft_free(s_dft);
	pvda_glwe_free(s);
	pvda_backend_free(other);
	pvda_glwe_free(y);
	pvda_glwe_free(x);
	pvda_glwe_dft_free(dft);
	pvda_gadget_free(gad);
	pvda_gadget_prep_free(gp);
	pvda_ggsw_ksk_free(gk);
	pvda_ggsw_prep_free(prep);
	pvda_ksk_free(ksk);
	pvda_autokey_set_free(keys);
	ctx_delete(&c);
}

PVDA_TEST(ggsw_errors, key_operations_between_bases)
{
	Ctx c;
	ctx_init(&c);
	PvdaGlweParams p = pvda_test_glwe_params(CN, CK, 8, C_LIMBS);
	PvdaGadgetParams g;
	PVDA_ASSERT(pvda_gadget_params_init(&g, &c.params_glwe, p.log2_base, 3) == 0);
	PvdaKsk* ksk     = pvda_ksk_new(c.module, &g);
	PvdaAutokey* key = pvda_autokey_new(c.module, &g);
	PvdaGlwe* a      = pvda_glwe_new(c.module, &p);
	PvdaGlwe* res    = pvda_glwe_new(c.module, &c.params_glwe);
	PVDA_ASSERT(ksk && key && a && res);
	PVDA_ASSERT(pvda_ksk_keygen(c.module, pvda_test_rng(), ksk, c.sk_prep, c.sk_prep, &c.noise) == 0);
	PVDA_ASSERT(pvda_autokey_keygen(c.module, pvda_test_rng(), key, c.sk_prep, 5, &c.noise) == 0);
	PVDA_ASSERT(PVDA_EQ(int, pvda_glwe_keyswitch(c.module, &res->v, &a->v, ksk), PVDA_STATUS_INVALID_ARGUMENT));
	PVDA_ASSERT(PVDA_EQ(int, pvda_glwe_automorphism(c.module, &res->v, &a->v, key), PVDA_STATUS_INVALID_ARGUMENT));
	pvda_glwe_free(res);
	pvda_glwe_free(a);
	pvda_autokey_free(key);
	pvda_ksk_free(ksk);
	ctx_delete(&c);
}

PVDA_TEST(expand, ggsw_rows_are_normalized)
{
	Ctx c;
	ctx_init(&c);
	const uint64_t l     = c.params_ggsw.in.nb_limbs_body;
	PvdaGadgetParams g   = gadget_params(&c, l);
	PvdaAutokeySet* keys = all_autokeys(&c, &g);
	PvdaGgswKsk* ksk     = pvda_ggsw_ksk_new(c.module, &c.params_ggsw);
	PvdaGlwe* packed     = pvda_glwe_new(c.module, &c.params_glwe);
	PvdaZnx* m           = pvda_znx_new(CN);
	PvdaGgsw* res[2]     = {pvda_ggsw_new(c.module, &c.params_ggsw), pvda_ggsw_new(c.module, &c.params_ggsw)};
	PVDA_ASSERT(ksk && packed && m && res[0] && res[1]);
	memset(m->ptr, 0, CN * sizeof(*m->ptr));
	m->ptr[1] = 1;
	PVDA_ASSERT(pvda_ggsw_ksk_keygen(c.module, pvda_test_rng(), ksk, c.sk_prep, &c.noise) == 0);
	PVDA_ASSERT(pvda_gadget_encrypt_packed(c.module, pvda_test_rng(), &packed->v, &g, c.sk_prep, m, 2, &c.noise) == 0);
	PVDA_ASSERT(pvda_ggsw_expand(c.module, res, 2, &packed->v, keys, ksk) == 0);
	const int64_t half = INT64_C(1) << (CKAPPA - 1);
	for (int r = 0; r < 2; ++r)
	{
		const int64_t* coefs = pvda_test_ggsw_coefs(res[r]);
		uint64_t n           = c.params_ggsw.in.nb_limbs * c.params_ggsw.row.nb_limbs * CN;
		for (uint64_t i = 0; i < n; ++i) PVDA_ASSERT(coefs[i] >= -half && coefs[i] < half);
		pvda_ggsw_free(res[r]);
	}
	pvda_znx_free(m);
	pvda_glwe_free(packed);
	pvda_ggsw_ksk_free(ksk);
	pvda_autokey_set_free(keys);
	ctx_delete(&c);
}

PVDA_TEST(expand, rejects_invalid_arguments)
{
	Ctx c;
	ctx_init(&c);
	PvdaGadgetParams g    = gadget_params(&c, 2);
	PvdaAutokeySet* empty = pvda_autokey_set_new(2 * CN);
	PvdaAutokeySet* keys  = all_autokeys(&c, &g);
	PvdaGlwe* ct          = pvda_glwe_new(c.module, &c.params_glwe);
	PvdaGlwe* res         = pvda_glwe_new(c.module, &c.params_glwe);
	PvdaTnx* m            = &(PvdaTnx){.nn = CN, .ptr = (uint64_t[CN]){0}};
	PVDA_ASSERT(pvda_tnx_sample_uniform(pvda_test_rng(), m) == 0);
	PVDA_ASSERT(pvda_test_glwe_encrypt_tnx(c.module, &ct->v, c.sk_prep, m, &c.noise) == 0);

	// n = 1 needs no key and returns a copy
	PVDA_ASSERT(PVDA_EQ(int, pvda_glwe_trace(c.module, &res->v, &ct->v, 1, 0, empty), 0));
	PVDA_ASSERT(pvda_test_glwe_is_equal(&res->v, &ct->v));

	PVDA_ASSERT(PVDA_EQ(int, pvda_glwe_trace(c.module, &res->v, &ct->v, 0, 0, keys), PVDA_STATUS_INVALID_ARGUMENT));
	PVDA_ASSERT(PVDA_EQ(int, pvda_glwe_trace(c.module, &res->v, &ct->v, 4, 4, keys), PVDA_STATUS_INVALID_ARGUMENT));
	PVDA_ASSERT(
	    PVDA_EQ(int, pvda_glwe_trace(c.module, &res->v, &ct->v, CN + 1, 0, keys), PVDA_STATUS_INVALID_ARGUMENT));
	PVDA_ASSERT(pvda_glwe_trace(c.module, &res->v, &ct->v, 2, 0, empty) != PVDA_STATUS_OK);  // missing key
	PVDA_ASSERT(PVDA_EQ(int, pvda_glwe_expand(c.module, &res->v, 0, &ct->v, keys), PVDA_STATUS_INVALID_ARGUMENT));

	// A ciphertext of another backend
	PvdaBackend* other = pvda_test_backend(CN);
	PvdaGlwe* foreign  = pvda_glwe_new(other, &c.params_glwe);
	PvdaGadget* gadget = pvda_gadget_new(c.module, &g);
	for (uint64_t n = 1; n <= 2; ++n)
	{
		PvdaGlweView out_v[2] = {res->v, ct->v};
		PVDA_ASSERT(
		    PVDA_EQ(int, pvda_glwe_trace(c.module, &res->v, &foreign->v, n, 0, keys), PVDA_STATUS_INVALID_ARGUMENT));
		PVDA_ASSERT(
		    PVDA_EQ(int, pvda_glwe_expand(c.module, out_v, n, &foreign->v, keys), PVDA_STATUS_INVALID_ARGUMENT));
	}
	PVDA_ASSERT(
	    PVDA_EQ(int, pvda_gadget_expand(c.module, &gadget, 1, &foreign->v, keys), PVDA_STATUS_INVALID_ARGUMENT));
	pvda_gadget_free(gadget);
	pvda_glwe_free(foreign);
	pvda_backend_free(other);

	PvdaAutokey* unset = pvda_autokey_new(c.module, &g);
	PVDA_ASSERT(PVDA_EQ(int, pvda_glwe_automorphism(c.module, &res->v, &ct->v, unset), PVDA_STATUS_INVALID_ARGUMENT));

	// GGSW keys whose rows, then whose inputs, have another base than the outputs: rejected before any row is written
	PvdaGlweParams other_base = pvda_test_glwe_params(CN, CK, CKAPPA + 1, C_LIMBS);
	PvdaGgswParams kp_row, kp_in;
	PVDA_ASSERT(pvda_ggsw_params_init(&kp_row, &c.params_glwe, &other_base) == 0);
	PVDA_ASSERT(pvda_ggsw_params_init(&kp_in, &other_base, &c.params_glwe) == 0);
	PvdaGgswKsk* ksk_row = pvda_ggsw_ksk_new(c.module, &kp_row);
	PvdaGgswKsk* ksk_in  = pvda_ggsw_ksk_new(c.module, &kp_in);
	PvdaGgsw* out        = pvda_ggsw_new(c.module, &c.params_ggsw);
	uint64_t out_coefs   = c.params_ggsw.in.nb_limbs * c.params_ggsw.row.nb_limbs * CN;
	PVDA_ASSERT(PVDA_EQ(int, pvda_ggsw_expand(c.module, &out, 1, &ct->v, keys, ksk_row), PVDA_STATUS_INVALID_ARGUMENT));
	PVDA_ASSERT(all_zero(pvda_test_ggsw_coefs(out), out_coefs));
	PVDA_ASSERT(PVDA_EQ(int, pvda_ggsw_expand(c.module, &out, 1, &ct->v, keys, ksk_in), PVDA_STATUS_INVALID_ARGUMENT));
	PVDA_ASSERT(all_zero(pvda_test_ggsw_coefs(out), out_coefs));

	pvda_ggsw_free(out);
	pvda_ggsw_ksk_free(ksk_in);
	pvda_ggsw_ksk_free(ksk_row);
	pvda_autokey_set_free(keys);
	pvda_autokey_free(unset);
	pvda_glwe_free(res);
	pvda_glwe_free(ct);
	pvda_autokey_set_free(empty);
	ctx_delete(&c);
}

PVDA_TEST(expand, rejects_invalid_outputs)
{
	Ctx c;
	ctx_init(&c);
	const PvdaBackend* be = c.module;
	PvdaGadgetParams g2   = gadget_params(&c, 2);
	PvdaGadgetParams g3   = gadget_params(&c, 3);
	PvdaGlweParams uneven = pvda_test_glwe_params(CN, CK, CKAPPA, C_LIMBS - 1);
	PvdaGlweParams longer = pvda_test_glwe_params(CN, CK, CKAPPA, C_LIMBS + CK + 1);
	PvdaGgswParams uneven_in, longer_in;
	PVDA_ASSERT(pvda_ggsw_params_init(&uneven_in, &uneven, &c.params_glwe) == 0);
	PVDA_ASSERT(pvda_ggsw_params_init(&longer_in, &longer, &c.params_glwe) == 0);
	PvdaAutokeySet* keys = all_autokeys(&c, &g2);
	PvdaGgswKsk* ksk     = pvda_ggsw_ksk_new(be, &c.params_ggsw);
	PvdaGlwe* ct         = pvda_glwe_new(be, &c.params_glwe);
	PvdaGadget* d[2]     = {pvda_gadget_new(be, &g2), pvda_gadget_new(be, &g3)};
	PvdaGadgetPrep* prep = pvda_gadget_prep_new(be, &g3);
	PvdaGgsw* g[3] = {pvda_ggsw_new(be, &c.params_ggsw), pvda_ggsw_new(be, &longer_in), pvda_ggsw_new(be, &uneven_in)};
	PVDA_ASSERT(ksk && ct && d[0] && d[1] && prep && g[0] && g[1] && g[2]);

	PVDA_ASSERT(PVDA_EQ(int, pvda_gadget_expand(be, d, 2, &ct->v, keys), PVDA_STATUS_SIZE_MISMATCH));
	PVDA_ASSERT(PVDA_EQ(int, pvda_gadget_prepare(be, prep, d[0]), PVDA_STATUS_SIZE_MISMATCH));
	PVDA_ASSERT(PVDA_EQ(int, pvda_ggsw_expand(be, g, 2, &ct->v, keys, ksk), PVDA_STATUS_SIZE_MISMATCH));
	PVDA_ASSERT(PVDA_EQ(int, pvda_ggsw_expand(be, &g[2], 1, &ct->v, keys, ksk), PVDA_STATUS_INVALID_ARGUMENT));

	// More rows than coefficients
	PvdaGadget* same[CN / 2 + 1];
	for (int i = 0; i <= CN / 2; ++i) same[i] = d[0];
	PVDA_ASSERT(PVDA_EQ(int, pvda_gadget_expand(be, same, CN / 2 + 1, &ct->v, keys), PVDA_STATUS_INVALID_ARGUMENT));

	for (int i = 0; i < 3; ++i) pvda_ggsw_free(g[i]);
	pvda_gadget_prep_free(prep);
	pvda_gadget_free(d[1]);
	pvda_gadget_free(d[0]);
	pvda_glwe_free(ct);
	pvda_ggsw_ksk_free(ksk);
	pvda_autokey_set_free(keys);
	ctx_delete(&c);
}

PVDA_TEST(ksk, rejects_another_ring_dimension)
{
	PvdaBackend* small = pvda_test_backend(CN / 2);
	Ctx c;
	ctx_init(&c);
	PvdaGadgetParams g = gadget_params(&c, 2);
	PVDA_ASSERT(pvda_ksk_new(small, &g) == NULL);
	PVDA_ASSERT(pvda_ggsw_ksk_new(small, &c.params_ggsw) == NULL);
	pvda_backend_free(small);
	ctx_delete(&c);
}
