#include <inttypes.h>
#include <math.h>
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#include "adapter/backend_internal.h"
#include "common/log_internal.h"
#include "common/math_internal.h"
#include "pvda/glwe/dft.h"
#include "pvda/glwe/glwe.h"
#include "pvda/glwe/sk.h"
#include "pvda/poly/biv.h"
#include "pvda/poly/sample.h"
#include "pvda/poly/univ.h"
#include "pvda_test.h"
#include "test_utils.h"

// Tests of glwe.h and dft.h (views, encryption, arithmetic, DFT conversions, error paths), checked on decrypted
// values. Parameters: N = 256, k = 2, K = 12, l_a = l_b = 4 (48 bits), normal noise of stdev 2^-40.

#define GN      256
#define GK      2
#define GKAPPA  12
#define G_LIMBS 12

// Decryption error bound: far above the noise (2^-40 per encryption, a few encryptions summed) and far below the
// messages (uniform on the torus): 2^-30, i.e. 2^34 in TnX units.
#define MAX_ERR (UINT64_C(1) << 34)

typedef struct
{
	PvdaBackend* module;
	PvdaGlweParams params;
	PvdaNoise noise;
	PvdaGlweSk* sk;
	PvdaGlweSkPrep* sk_prep;
} Ctx;

static Ctx ctx_new(void)
{
	Ctx c;
	c.module = pvda_test_backend(GN);
	PvdaSeed seed;
	for (int i = 0; i < PVDA_SEED_BYTES; ++i) seed.bytes[i] = (uint8_t)(5 * i + 1);
	pvda_test_set_rng(PVDA_RNG_CPU, &seed);
	c.params  = pvda_test_glwe_params(GN, GK, GKAPPA, G_LIMBS);
	c.noise   = (PvdaNoise){PVDA_NOISE_NORMAL, ldexp(1.0, -40)};
	c.sk      = pvda_glwe_sk_new(&c.params);
	c.sk_prep = pvda_glwe_sk_prep_new(c.module, &c.params);
	PVDA_ASSERT(pvda_glwe_sk_sample_ternary(pvda_test_rng(), c.sk) == 0);
	PVDA_ASSERT(pvda_glwe_sk_prepare(c.module, c.sk_prep, c.sk) == 0);
	return c;
}

static void ctx_delete(Ctx* c)
{
	pvda_glwe_sk_prep_free(c->sk_prep);
	pvda_glwe_sk_free(c->sk);
	pvda_backend_free(c->module);
}

/** @brief Encrypts a random TnX message, returned in m. */
static PvdaGlwe* encrypt_random(Ctx* c, PvdaTnx* m)
{
	PvdaGlwe* ct = pvda_glwe_new(c->module, &c->params);
	PVDA_ASSERT(pvda_tnx_sample_uniform(pvda_test_rng(), m) == 0);
	PVDA_ASSERT(pvda_test_glwe_encrypt_tnx(c->module, &ct->v, c->sk_prep, m, &c->noise) == 0);
	return ct;
}

/** @brief Asserts that ct decrypts to expected (up to the noise). */
static void assert_decrypts_to(Ctx* c, const PvdaGlweView* ct, const PvdaTnx* expected)
{
	PvdaBiv* dec = pvda_biv_new(c->module, c->params.nb_limbs_mask, c->params.log2_base);
	PvdaTnx* got = &(PvdaTnx){.nn = GN, .ptr = (uint64_t[GN]){0}};
	PVDA_ASSERT(pvda_glwe_decrypt(c->module, &dec->v, c->sk_prep, ct) == 0);
	PVDA_ASSERT(pvda_biv_to_tnx(c->module, got, &dec->v, 0) == 0);
	for (int p = 0; p < GN; ++p)
		PVDA_ASSERT_MSG(PVDA_LT(u64, pvdai_tnx_get_torus_distance(got->ptr[p], expected->ptr[p]), MAX_ERR),
		                "coef %d: %" PRIx64 " vs %" PRIx64, p, got->ptr[p], expected->ptr[p]);
	pvda_biv_free(dec);
}

// =============================================
// |                                           |
// |                  Views                    |
// |                                           |
// =============================================

PVDA_TEST(glwe_views, extract_poly_view_and_as_biv)
{
	PvdaGlweParams params_val    = pvda_test_glwe_params(GN, GK, GKAPPA, G_LIMBS - 1);
	const PvdaGlweParams* params = &params_val;
	PvdaBackend* module          = pvda_test_backend(GN);
	PvdaGlwe* ct                 = pvda_glwe_new(module, params);  // l_b = l_a - 1
	uint64_t l_a = params->nb_limbs_mask, l_b = params->nb_limbs_body;
	PVDA_ASSERT(PVDA_EQ(u64, l_b + 1, l_a));

	// Limb-major layout: limb i of element j starts at (i * (k + 1) + j) * N
	for (uint64_t j = 0; j <= GK; ++j)
	{
		PvdaBivView v = pvda_glwe_get_poly(&ct->v, j);
		PVDA_ASSERT(PVDA_EQ(u64, v.nn, GN));
		PVDA_ASSERT(PVDA_EQ(u64, v.nb_limbs, j == GK ? l_b : l_a));
		PVDA_ASSERT(PVDA_EQ(i64, v.stride, (GK + 1) * GN));
		PVDA_ASSERT(PVDA_EQ(ptr, v.ptr, ct->v.ptr + j * GN));
		pvda_test_biv_set(&v, v.nb_limbs - 1, 3, (int64_t)j + 1);
		const int64_t* coefs = pvda_test_glwe_coefs(&ct->v);
		PVDA_ASSERT(PVDA_EQ(i64, coefs[((v.nb_limbs - 1) * (GK + 1) + j) * GN + 3], (int64_t)j + 1));
	}

	PvdaBivView flat = pvda_glwe_get_biv(&ct->v);
	PVDA_ASSERT(PVDA_EQ(u64, flat.nn, GN));
	PVDA_ASSERT(PVDA_EQ(u64, flat.nb_limbs, G_LIMBS - 1));
	PVDA_ASSERT(PVDA_EQ(i64, flat.stride, GN));
	PVDA_ASSERT(PVDA_EQ(ptr, flat.ptr, ct->v.ptr));

	pvda_glwe_free(ct);
	pvda_glwe_free(NULL);
	pvda_backend_free(module);
}

PVDA_TEST(glwe_views, new_glwe_is_zero)
{
	PvdaGlweParams params_val    = pvda_test_glwe_params(GN, GK, GKAPPA, G_LIMBS);
	const PvdaGlweParams* params = &params_val;
	PvdaBackend* module          = pvda_test_backend(GN);
	PvdaGlwe* ct                 = pvda_glwe_new(module, params);
	PVDA_ASSERT(pvda_glwe_params_is_equal(&ct->v.params, params));
	PVDA_ASSERT(PVDA_EQ(ptr, (const void*)ct->v.backend, (const void*)module));
	const int64_t* coefs = pvda_test_glwe_coefs(&ct->v);
	for (uint64_t i = 0; i < (params->nb_limbs * params->nn); ++i) PVDA_ASSERT(PVDA_EQ(i64, coefs[i], 0));
	pvda_glwe_free(ct);
	pvda_backend_free(module);
}

// =============================================
// |                                           |
// |          Encryption / decryption          |
// |                                           |
// =============================================

PVDA_TEST(glwe_encrypt, tnx_and_rnx_messages)
{
	Ctx c        = ctx_new();
	PvdaTnx* m   = &(PvdaTnx){.nn = GN, .ptr = (uint64_t[GN]){0}};
	PvdaGlwe* ct = encrypt_random(&c, m);
	assert_decrypts_to(&c, &ct->v, m);

	// RnX message: same values read as reals in [-1/2, 1/2)
	PvdaRnx* r = &(PvdaRnx){.nn = GN, .ptr = (double[GN]){0}};
	PVDA_ASSERT(pvda_tnx_to_rnx(r, m) == 0);
	PVDA_ASSERT(pvda_test_glwe_encrypt_rnx(c.module, &ct->v, c.sk_prep, r, &c.noise) == 0);
	assert_decrypts_to(&c, &ct->v, m);

	// Two encryptions of the same message differ (fresh mask and noise)
	PvdaGlwe* ct2 = pvda_glwe_new(c.module, &c.params);
	PVDA_ASSERT(pvda_test_glwe_encrypt_tnx(c.module, &ct2->v, c.sk_prep, m, &c.noise) == 0);
	PVDA_ASSERT(!pvda_test_glwe_is_equal(&ct->v, &ct2->v));

	pvda_glwe_free(ct2);
	pvda_glwe_free(ct);
	ctx_delete(&c);
}

PVDA_TEST(glwe_encrypt, zero_ciphertext_decrypts_to_zero)
{
	Ctx c         = ctx_new();
	PvdaGlwe* ct  = pvda_glwe_new(c.module, &c.params);
	PvdaTnx* zero = &(PvdaTnx){.nn = GN, .ptr = (uint64_t[GN]){0}};
	assert_decrypts_to(&c, &ct->v, zero);
	pvda_glwe_free(ct);
	ctx_delete(&c);
}

// =============================================
// |                                           |
// |                Arithmetic                 |
// |                                           |
// =============================================

PVDA_TEST(glwe_arith, add_sub_negate)
{
	Ctx c             = ctx_new();
	PvdaTnx* m1       = &(PvdaTnx){.nn = GN, .ptr = (uint64_t[GN]){0}};
	PvdaTnx* m2       = &(PvdaTnx){.nn = GN, .ptr = (uint64_t[GN]){0}};
	PvdaTnx* expected = &(PvdaTnx){.nn = GN, .ptr = (uint64_t[GN]){0}};
	PvdaGlwe* c1      = encrypt_random(&c, m1);
	PvdaGlwe* c2      = encrypt_random(&c, m2);
	PvdaGlwe* res     = pvda_glwe_new(c.module, &c.params);

	PVDA_ASSERT(PVDA_EQ(int, pvda_glwe_add(c.module, &res->v, &c1->v, &c2->v), 0));
	for (int p = 0; p < GN; ++p) expected->ptr[p] = m1->ptr[p] + m2->ptr[p];
	assert_decrypts_to(&c, &res->v, expected);

	PVDA_ASSERT(PVDA_EQ(int, pvda_glwe_sub(c.module, &res->v, &c1->v, &c2->v), 0));
	for (int p = 0; p < GN; ++p) expected->ptr[p] = m1->ptr[p] - m2->ptr[p];
	assert_decrypts_to(&c, &res->v, expected);

	PVDA_ASSERT(PVDA_EQ(int, pvda_glwe_neg(c.module, &res->v, &c1->v), 0));
	for (int p = 0; p < GN; ++p) expected->ptr[p] = -m1->ptr[p];
	assert_decrypts_to(&c, &res->v, expected);
	// Coefficient-wise negation
	const int64_t* neg      = pvda_test_glwe_coefs(&res->v);
	const int64_t* c1_coefs = pvda_test_glwe_coefs(&c1->v);
	for (uint64_t i = 0; i < (c.params.nb_limbs * c.params.nn); ++i) PVDA_ASSERT(PVDA_EQ(i64, neg[i], -c1_coefs[i]));

	// In place: c1 - c1 = 0 exactly
	PVDA_ASSERT(PVDA_EQ(int, pvda_glwe_sub(c.module, &c1->v, &c1->v, &c1->v), 0));
	c1_coefs = pvda_test_glwe_coefs(&c1->v);
	for (uint64_t i = 0; i < (c.params.nb_limbs * c.params.nn); ++i) PVDA_ASSERT(PVDA_EQ(i64, c1_coefs[i], 0));

	pvda_glwe_free(res);
	pvda_glwe_free(c2);
	pvda_glwe_free(c1);
	ctx_delete(&c);
}

PVDA_TEST(glwe_arith, normalize_after_many_additions)
{
	Ctx c             = ctx_new();
	PvdaTnx* m        = &(PvdaTnx){.nn = GN, .ptr = (uint64_t[GN]){0}};
	PvdaTnx* expected = &(PvdaTnx){.nn = GN, .ptr = (uint64_t[GN]){0}};
	PvdaGlwe* ct      = encrypt_random(&c, m);
	PvdaGlwe* acc     = pvda_glwe_new(c.module, &c.params);

	// 64 additions without normalization: digits grow beyond [-2^(K-1), 2^(K-1))
	for (int r = 0; r < 64; ++r) PVDA_ASSERT(pvda_glwe_add(c.module, &acc->v, &acc->v, &ct->v) == 0);
	for (int p = 0; p < GN; ++p) expected->ptr[p] = 64 * m->ptr[p];

	PVDA_ASSERT(PVDA_EQ(int, pvda_glwe_normalize(c.module, &acc->v, &acc->v), 0));
	const int64_t* digits = pvda_test_glwe_coefs(&acc->v);
	for (uint64_t i = 0; i < (c.params.nb_limbs * c.params.nn); ++i)
		PVDA_ASSERT_MSG(digits[i] >= -(1 << (GKAPPA - 1)) && digits[i] < (1 << (GKAPPA - 1)), "coef %" PRIu64, i);
	// 64 noises of stdev 2^-40: still far below the bound
	assert_decrypts_to(&c, &acc->v, expected);

	pvda_glwe_free(acc);
	pvda_glwe_free(ct);
	ctx_delete(&c);
}

PVDA_TEST(glwe_arith, mult_const_by_monomial_and_dft_paths)
{
	Ctx c             = ctx_new();
	PvdaTnx* m        = &(PvdaTnx){.nn = GN, .ptr = (uint64_t[GN]){0}};
	PvdaTnx* expected = &(PvdaTnx){.nn = GN, .ptr = (uint64_t[GN]){0}};
	PvdaGlwe* ct      = encrypt_random(&c, m);
	PvdaGlwe* res     = pvda_glwe_new(c.module, &c.params);
	PvdaGlwe* res2    = pvda_glwe_new(c.module, &c.params);

	// u = -X^3: m * u is a negacyclic rotation with a sign change
	PvdaZnx* u       = pvda_znx_new(c.params.nn);
	PvdaZnxPrep* u_p = pvda_znx_prep_new(c.module);
	pvda_znx_zero(u);
	u->ptr[3] = -1;
	PVDA_ASSERT(pvda_znx_coef_to_prep(c.module, u_p, u) == 0);
	for (int p = 0; p < GN; ++p) expected->ptr[p] = p >= 3 ? -m->ptr[p - 3] : m->ptr[p - 3 + GN];

	PVDA_ASSERT(PVDA_EQ(int, pvda_glwe_mul_poly(c.module, &res->v, &ct->v, u_p), 0));
	assert_decrypts_to(&c, &res->v, expected);

	// DFT round trip is exact
	PvdaGlweDft* d1 = pvda_glwe_dft_new(c.module, &c.params);
	PvdaGlweDft* d2 = pvda_glwe_dft_new(c.module, &c.params);
	PVDA_ASSERT((d1) != NULL);
	PVDA_ASSERT(PVDA_EQ(int, pvda_glwe_coef_to_dft(c.module, d1, &ct->v), 0));
	PVDA_ASSERT(PVDA_EQ(int, pvda_glwe_dft_to_coef(c.module, &res2->v, d1), 0));
	PVDA_ASSERT(pvda_test_glwe_is_equal(&res2->v, &ct->v));

	// glwe_dft_mult_const gives the same ciphertext as glwe_mult_const
	PVDA_ASSERT(PVDA_EQ(int, pvda_glwe_dft_mul_poly(c.module, d2, d1, u_p), 0));
	PVDA_ASSERT(PVDA_EQ(int, pvda_glwe_dft_to_coef(c.module, &res2->v, d2), 0));
	PVDA_ASSERT(pvda_test_glwe_is_equal(&res2->v, &res->v));

	// pvda_glwe_dft_add gives the same ciphertext as pvda_glwe_add
	PVDA_ASSERT(PVDA_EQ(int, pvda_glwe_dft_add(c.module, d2, d1, d1), 0));
	PVDA_ASSERT(PVDA_EQ(int, pvda_glwe_dft_to_coef(c.module, &res2->v, d2), 0));
	PVDA_ASSERT(PVDA_EQ(int, pvda_glwe_add(c.module, &res->v, &ct->v, &ct->v), 0));
	PVDA_ASSERT(pvda_test_glwe_is_equal(&res2->v, &res->v));

	pvda_glwe_dft_free(d2);
	pvda_glwe_dft_free(d1);
	pvda_glwe_dft_free(NULL);
	pvda_znx_prep_free(c.module, u_p);
	pvda_znx_free(u);
	pvda_glwe_free(res2);
	pvda_glwe_free(res);
	pvda_glwe_free(ct);
	ctx_delete(&c);
}

// =============================================
// |                                           |
// |      Zero, aliasing and limb counts       |
// |                                           |
// =============================================

/** @brief Asserts that every coefficient of got is within max_err of expected on the torus. */
static void assert_close(const PvdaTnx* got, const PvdaTnx* expected, uint64_t max_err)
{
	for (int p = 0; p < GN; ++p)
		PVDA_ASSERT_MSG(PVDA_LT(u64, pvdai_tnx_get_torus_distance(got->ptr[p], expected->ptr[p]), max_err),
		                "coef %d: %" PRIx64 " vs %" PRIx64, p, got->ptr[p], expected->ptr[p]);
}

/** @brief Decrypts ct into a TnX. */
static void decrypt_tnx(Ctx* c, const PvdaGlweView* ct, PvdaTnx* res)
{
	PvdaBiv* dec = pvda_biv_new(c->module, ct->params.nb_limbs_mask, ct->params.log2_base);
	PVDA_ASSERT(pvda_glwe_decrypt(c->module, &dec->v, c->sk_prep, ct) == 0);
	PVDA_ASSERT(pvda_biv_to_tnx(c->module, res, &dec->v, 0) == 0);
	pvda_biv_free(dec);
}

PVDA_TEST(glwe_arith, zero_and_aliased_outputs)
{
	Ctx c        = ctx_new();
	PvdaTnx* ma  = &(PvdaTnx){.nn = GN, .ptr = (uint64_t[GN]){0}};
	PvdaTnx* mb  = &(PvdaTnx){.nn = GN, .ptr = (uint64_t[GN]){0}};
	PvdaTnx* exp = &(PvdaTnx){.nn = GN, .ptr = (uint64_t[GN]){0}};
	PvdaGlwe* a  = encrypt_random(&c, ma);
	PvdaGlwe* b  = encrypt_random(&c, mb);

	// x = a, then x += b, x -= b, x = -x, each with the output aliased to the first input
	PvdaGlwe* x = pvda_glwe_new(c.module, &c.params);
	PVDA_ASSERT(pvda_glwe_copy(c.module, &x->v, &a->v) == 0);
	PVDA_ASSERT(pvda_glwe_add(c.module, &x->v, &x->v, &b->v) == 0);
	for (int p = 0; p < GN; ++p) exp->ptr[p] = ma->ptr[p] + mb->ptr[p];
	assert_decrypts_to(&c, &x->v, exp);
	PVDA_ASSERT(pvda_glwe_sub(c.module, &x->v, &x->v, &b->v) == 0);
	assert_decrypts_to(&c, &x->v, ma);
	PVDA_ASSERT(pvda_glwe_neg(c.module, &x->v, &x->v) == 0);
	for (int p = 0; p < GN; ++p) exp->ptr[p] = -ma->ptr[p];
	assert_decrypts_to(&c, &x->v, exp);

	// x = b - x with the output aliased to the second input
	PVDA_ASSERT(pvda_glwe_sub(c.module, &x->v, &b->v, &x->v) == 0);
	for (int p = 0; p < GN; ++p) exp->ptr[p] = mb->ptr[p] + ma->ptr[p];
	assert_decrypts_to(&c, &x->v, exp);

	// The zero ciphertext decrypts to exactly 0
	PVDA_ASSERT(pvda_glwe_zero(c.module, &x->v) == 0);
	PvdaTnx* got = &(PvdaTnx){.nn = GN, .ptr = (uint64_t[GN]){0}};
	decrypt_tnx(&c, &x->v, got);
	for (int p = 0; p < GN; ++p) PVDA_ASSERT(PVDA_EQ(u64, got->ptr[p], 0));

	pvda_glwe_free(x);
	pvda_glwe_free(b);
	pvda_glwe_free(a);
	ctx_delete(&c);
}

PVDA_TEST(glwe_arith, products_and_normalize_with_aliased_outputs)
{
	Ctx c                = ctx_new();
	const PvdaZnxPrep* u = pvda_glwe_sk_prep_get_poly(c.sk_prep, 0);
	PvdaTnx* m           = &(PvdaTnx){.nn = GN, .ptr = (uint64_t[GN]){0}};
	PvdaGlwe* a          = encrypt_random(&c, m);
	PvdaGlwe* b          = encrypt_random(&c, m);
	PvdaGlwe* ref        = pvda_glwe_new(c.module, &c.params);
	PvdaGlwe* x          = pvda_glwe_new(c.module, &c.params);

	PVDA_ASSERT(pvda_glwe_mul_poly(c.module, &ref->v, &a->v, u) == 0);
	PVDA_ASSERT(pvda_glwe_copy(c.module, &x->v, &a->v) == 0);
	PVDA_ASSERT(pvda_glwe_mul_poly(c.module, &x->v, &x->v, u) == 0);
	PVDA_ASSERT(pvda_test_glwe_is_equal(&ref->v, &x->v));

	// x is not normalized
	PVDA_ASSERT(pvda_glwe_normalize(c.module, &ref->v, &x->v) == 0);
	PVDA_ASSERT(pvda_glwe_normalize(c.module, &x->v, &x->v) == 0);
	PVDA_ASSERT(pvda_test_glwe_is_equal(&ref->v, &x->v));

	PvdaGlweDft* da   = pvda_glwe_dft_new(c.module, &c.params);
	PvdaGlweDft* db   = pvda_glwe_dft_new(c.module, &c.params);
	PvdaGlweDft* dref = pvda_glwe_dft_new(c.module, &c.params);
	PVDA_ASSERT(pvda_glwe_coef_to_dft(c.module, da, &a->v) == 0);
	PVDA_ASSERT(pvda_glwe_coef_to_dft(c.module, db, &b->v) == 0);

	PVDA_ASSERT(pvda_glwe_dft_add(c.module, dref, da, db) == 0);
	PVDA_ASSERT(pvda_glwe_dft_to_coef(c.module, &ref->v, dref) == 0);
	PVDA_ASSERT(pvda_glwe_dft_add(c.module, da, da, db) == 0);
	PVDA_ASSERT(pvda_glwe_dft_to_coef(c.module, &x->v, da) == 0);
	PVDA_ASSERT(pvda_test_glwe_is_equal(&ref->v, &x->v));

	PVDA_ASSERT(pvda_glwe_dft_mul_poly(c.module, dref, da, u) == 0);
	PVDA_ASSERT(pvda_glwe_dft_to_coef(c.module, &ref->v, dref) == 0);
	PVDA_ASSERT(pvda_glwe_dft_mul_poly(c.module, da, da, u) == 0);
	PVDA_ASSERT(pvda_glwe_dft_to_coef(c.module, &x->v, da) == 0);
	PVDA_ASSERT(pvda_test_glwe_is_equal(&ref->v, &x->v));

	pvda_glwe_dft_free(dref);
	pvda_glwe_dft_free(db);
	pvda_glwe_dft_free(da);
	pvda_glwe_free(x);
	pvda_glwe_free(ref);
	pvda_glwe_free(b);
	pvda_glwe_free(a);
	ctx_delete(&c);
}

PVDA_TEST(glwe_arith, message_in_the_ciphertext)
{
	Ctx c       = ctx_new();
	PvdaTnx* m  = &(PvdaTnx){.nn = GN, .ptr = (uint64_t[GN]){0}};
	PvdaGlwe* a = pvda_glwe_new(c.module, &c.params);
	PVDA_ASSERT(pvda_tnx_sample_uniform(pvda_test_rng(), m) == 0);

	// Encryption of the message held by the body, then decryption into the body
	PvdaBivView body = pvda_glwe_get_poly(&a->v, GK);
	PVDA_ASSERT(pvda_tnx_to_biv(c.module, &body, m, 0) == 0);
	PVDA_ASSERT(pvda_glwe_encrypt(c.module, pvda_test_rng(), &a->v, c.sk_prep, &body, &c.noise) == 0);
	assert_decrypts_to(&c, &a->v, m);
	PVDA_ASSERT(pvda_glwe_decrypt(c.module, &body, c.sk_prep, &a->v) == 0);
	PvdaTnx* got = &(PvdaTnx){.nn = GN, .ptr = (uint64_t[GN]){0}};
	PVDA_ASSERT(pvda_biv_to_tnx(c.module, got, &body, 0) == 0);
	assert_close(got, m, MAX_ERR);

	pvda_glwe_free(a);
	ctx_delete(&c);
}

PVDA_TEST(glwe_arith, copies_between_backends)
{
	Ctx c              = ctx_new();
	PvdaBackend* other = pvda_test_backend(GN);
	PvdaTnx* m         = &(PvdaTnx){.nn = GN, .ptr = (uint64_t[GN]){0}};
	PvdaGlwe* a        = encrypt_random(&c, m);

	PvdaGlweSkPrep* sk_o = pvda_glwe_sk_prep_new(other, &c.params);
	PVDA_ASSERT(pvda_glwe_sk_prepare(other, sk_o, c.sk) == 0);
	PvdaGlwe* b = pvda_glwe_new(other, &c.params);
	PVDA_ASSERT(pvda_glwe_copy(other, &b->v, &a->v) == 0);

	PvdaBiv* dec = pvda_biv_new(other, c.params.nb_limbs_mask, GKAPPA);
	PvdaTnx* got = &(PvdaTnx){.nn = GN, .ptr = (uint64_t[GN]){0}};
	PVDA_ASSERT(pvda_glwe_decrypt(other, &dec->v, sk_o, &b->v) == 0);
	PVDA_ASSERT(pvda_biv_to_tnx(other, got, &dec->v, 0) == 0);
	assert_close(got, m, MAX_ERR);

	// Any other operation rejects operands of two backends
	PVDA_ASSERT(PVDA_EQ(int, pvda_glwe_add(other, &b->v, &b->v, &a->v), PVDA_STATUS_INVALID_ARGUMENT));
	PVDA_ASSERT(PVDA_EQ(int, pvda_glwe_copy(c.module, &b->v, &a->v), PVDA_STATUS_INVALID_ARGUMENT));

	pvda_biv_free(dec);
	pvda_glwe_free(b);
	pvda_glwe_sk_prep_free(sk_o);
	pvda_glwe_free(a);
	pvda_backend_free(other);
	ctx_delete(&c);
}

PVDA_TEST(glwe_arith, operands_with_fewer_limbs)
{
	Ctx c       = ctx_new();
	PvdaTnx* ma = &(PvdaTnx){.nn = GN, .ptr = (uint64_t[GN]){0}};
	PvdaTnx* mb = &(PvdaTnx){.nn = GN, .ptr = (uint64_t[GN]){0}};
	PvdaTnx* s  = &(PvdaTnx){.nn = GN, .ptr = (uint64_t[GN]){0}};
	PvdaGlwe* a = encrypt_random(&c, ma);
	PvdaGlwe* b = encrypt_random(&c, mb);
	for (int p = 0; p < GN; ++p) s->ptr[p] = ma->ptr[p] + mb->ptr[p];

	// The first 2 limbs of each polynomial form a prefix of the memory: a 24-bit ciphertext
	PvdaGlweParams short_params = pvda_test_glwe_params(GN, GK, GKAPPA, GK * 2 + 2);
	PvdaGlweView a_short        = {.backend = c.module, .params = short_params, .ptr = a->v.ptr};
	PvdaGlweView b_short        = {.backend = c.module, .params = short_params, .ptr = b->v.ptr};
	// The dropped mask limbs (< 2^-24 each) are multiplied by the ternary key: an error below GN * 2^-24 = 2^-16
	const uint64_t max_err = UINT64_C(1) << 48;

	PvdaTnx* got = &(PvdaTnx){.nn = GN, .ptr = (uint64_t[GN]){0}};
	decrypt_tnx(&c, &a_short, got);
	assert_close(got, ma, max_err);

	// Short inputs, full output: the missing limbs read as zero
	PvdaGlwe* full = pvda_glwe_new(c.module, &c.params);
	PVDA_ASSERT(pvda_glwe_add(c.module, &full->v, &a_short, &b_short) == 0);
	decrypt_tnx(&c, &full->v, got);
	assert_close(got, s, 2 * max_err);

	// Full inputs, short output: the extra input limbs are ignored
	PvdaGlwe* short_out = pvda_glwe_new(c.module, &short_params);
	PVDA_ASSERT(pvda_glwe_add(c.module, &short_out->v, &a->v, &b->v) == 0);
	decrypt_tnx(&c, &short_out->v, got);
	assert_close(got, s, 2 * max_err);

	pvda_glwe_free(short_out);
	pvda_glwe_free(full);
	pvda_glwe_free(b);
	pvda_glwe_free(a);
	ctx_delete(&c);
}

// =============================================
// |                                           |
// |                Error paths                |
// |                                           |
// =============================================

PVDA_TEST(glwe_errors, mismatched_shapes_and_bases)
{
	Ctx c                   = ctx_new();
	PvdaGlweParams other_k  = pvda_test_glwe_params(GN, GK + 1, GKAPPA, (GK + 2) * 4);
	PvdaGlweParams other_b  = pvda_test_glwe_params(GN, GK, GKAPPA + 1, G_LIMBS);
	PvdaGlweParams other_nn = pvda_test_glwe_params(2 * GN, GK, GKAPPA, G_LIMBS);
	PvdaGlwe* a             = pvda_glwe_new(c.module, &c.params);
	PvdaGlwe* ak            = pvda_glwe_new(c.module, &other_k);
	PvdaGlwe* ab            = pvda_glwe_new(c.module, &other_b);

	PVDA_ASSERT(PVDA_EQ(int, pvda_glwe_add(c.module, &a->v, &a->v, &ak->v), PVDA_STATUS_SIZE_MISMATCH));
	PVDA_ASSERT(PVDA_EQ(int, pvda_glwe_copy(c.module, &a->v, &ab->v), PVDA_STATUS_INVALID_ARGUMENT));

	// Key and ciphertext of different k
	PVDA_ASSERT(PVDA_EQ(
	    int, pvda_glwe_encrypt(c.module, pvda_test_rng(), &ak->v, c.sk_prep, &(PvdaBivView){0}, &pvda_test_no_noise),
	    PVDA_STATUS_SIZE_MISMATCH));
	PvdaGlweSk* sk_k = pvda_glwe_sk_new(&other_k);
	PVDA_ASSERT(PVDA_EQ(int, pvda_glwe_sk_prepare(c.module, c.sk_prep, sk_k), PVDA_STATUS_SIZE_MISMATCH));

	// Message of another base
	PvdaBiv* m = pvda_biv_new(c.module, c.params.nb_limbs_mask, GKAPPA + 1);
	PVDA_ASSERT(PVDA_EQ(int, pvda_glwe_encrypt(c.module, pvda_test_rng(), &a->v, c.sk_prep, &m->v, &pvda_test_no_noise),
	                    PVDA_STATUS_INVALID_ARGUMENT));

	// Objects of another ring dimension than the backend
	PVDA_ASSERT(pvda_glwe_new(c.module, &other_nn) == NULL);
	PVDA_ASSERT(pvda_glwe_dft_new(c.module, &other_nn) == NULL);
	PVDA_ASSERT(pvda_glwe_sk_prep_new(c.module, &other_nn) == NULL);

	// Indices out of range give empty views
	PVDA_ASSERT(pvda_glwe_get_poly(&a->v, GK + 1).ptr == NULL);
	PVDA_ASSERT(pvda_glwe_sk_get_poly(c.sk, GK).ptr == NULL);
	PVDA_ASSERT(pvda_glwe_sk_prep_get_poly(c.sk_prep, GK) == NULL);
	PVDA_ASSERT(pvda_glwe_sk_prep_get_coef(c.sk_prep, GK).ptr == NULL);

	pvda_biv_free(m);
	pvda_glwe_sk_free(sk_k);
	pvda_glwe_free(ab);
	pvda_glwe_free(ak);
	pvda_glwe_free(a);
	ctx_delete(&c);
}

PVDA_TEST(glwe_errors, objects_of_another_backend)
{
	Ctx c                = ctx_new();
	PvdaBackend* other   = pvda_test_backend(GN);
	PvdaGlweSkPrep* sk_o = pvda_glwe_sk_prep_new(other, &c.params);
	PvdaGlweDft* dft_o   = pvda_glwe_dft_new(other, &c.params);
	PvdaGlweDft* dft     = pvda_glwe_dft_new(c.module, &c.params);
	PvdaGlwe* a          = pvda_glwe_new(c.module, &c.params);
	PvdaBiv* m           = pvda_biv_new(c.module, c.params.nb_limbs_mask, GKAPPA);
	PvdaBiv* dec         = pvda_biv_new(c.module, c.params.nb_limbs_mask, GKAPPA);
	PvdaRng* rng         = pvda_test_rng();

	PVDA_ASSERT(PVDA_EQ(int, pvda_glwe_sk_prepare(c.module, sk_o, c.sk), PVDA_STATUS_INVALID_ARGUMENT));
	PVDA_ASSERT(PVDA_EQ(int, pvda_glwe_encrypt(c.module, rng, &a->v, sk_o, &m->v, &pvda_test_no_noise),
	                    PVDA_STATUS_INVALID_ARGUMENT));
	PVDA_ASSERT(PVDA_EQ(int, pvda_glwe_decrypt(c.module, &dec->v, sk_o, &a->v), PVDA_STATUS_INVALID_ARGUMENT));
	PVDA_ASSERT(PVDA_EQ(int, pvda_glwe_coef_to_dft(c.module, dft_o, &a->v), PVDA_STATUS_INVALID_ARGUMENT));
	PVDA_ASSERT(PVDA_EQ(int, pvda_glwe_dft_to_coef(c.module, &a->v, dft_o), PVDA_STATUS_INVALID_ARGUMENT));
	PVDA_ASSERT(PVDA_EQ(int, pvda_glwe_dft_add(c.module, dft, dft, dft_o), PVDA_STATUS_INVALID_ARGUMENT));
	PVDA_ASSERT(PVDA_EQ(int, pvda_glwe_dft_mul_poly(c.module, dft, dft_o, pvda_glwe_sk_prep_get_poly(c.sk_prep, 0)),
	                    PVDA_STATUS_INVALID_ARGUMENT));

	pvda_biv_free(dec);
	pvda_biv_free(m);
	pvda_glwe_free(a);
	pvda_glwe_dft_free(dft);
	pvda_glwe_dft_free(dft_o);
	pvda_glwe_sk_prep_free(sk_o);
	pvda_backend_free(other);
	ctx_delete(&c);
}

PVDA_TEST(glwe_errors, two_ring_dimensions)
{
	// Two contexts of different ring dimensions, used in turn
	enum { SMALL = 64 };
	Ctx c                = ctx_new();
	PvdaBackend* small   = pvda_test_backend(SMALL);
	PvdaGlweParams p     = pvda_test_glwe_params(SMALL, 1, GKAPPA, 8);
	PvdaGlweSk* sk       = pvda_glwe_sk_new(&p);
	PvdaGlweSkPrep* sk_p = pvda_glwe_sk_prep_new(small, &p);
	PvdaRng* rng         = pvda_test_rng();
	PVDA_ASSERT(small && sk && sk_p);
	PVDA_ASSERT(pvda_glwe_sk_sample_ternary(rng, sk) == 0);
	PVDA_ASSERT(pvda_glwe_sk_prepare(small, sk_p, sk) == 0);

	PvdaTnx* m     = pvda_tnx_new(GN);
	PvdaTnx* m_s   = pvda_tnx_new(SMALL);
	PvdaTnx* got   = pvda_tnx_new(SMALL);
	PvdaGlwe* ct   = encrypt_random(&c, m);
	PvdaGlwe* ct_s = pvda_glwe_new(small, &p);
	PvdaBiv* dec   = pvda_biv_new(c.module, 4, GKAPPA);
	PvdaBiv* dec_s = pvda_biv_new(small, 4, GKAPPA);
	PVDA_ASSERT(m_s && got && ct_s && dec && dec_s);
	PVDA_ASSERT(pvda_tnx_sample_uniform(rng, m_s) == 0);
	PVDA_ASSERT(pvda_test_glwe_encrypt_tnx(small, &ct_s->v, sk_p, m_s, &c.noise) == 0);

	assert_decrypts_to(&c, &ct->v, m);
	PVDA_ASSERT(pvda_glwe_decrypt(small, &dec_s->v, sk_p, &ct_s->v) == 0);
	PVDA_ASSERT(pvda_biv_to_tnx(small, got, &dec_s->v, 0) == 0);
	for (int i = 0; i < SMALL; ++i)
		PVDA_ASSERT_MSG(PVDA_LT(u64, pvdai_tnx_get_torus_distance(got->ptr[i], m_s->ptr[i]), MAX_ERR), "coef %d", i);

	// Mixing them is an error, whichever backend is given
	const int mismatch = PVDA_STATUS_SIZE_MISMATCH;
	PVDA_ASSERT(PVDA_EQ(int, pvda_glwe_add(c.module, &ct->v, &ct->v, &ct_s->v), mismatch));
	PVDA_ASSERT(PVDA_EQ(int, pvda_glwe_add(small, &ct_s->v, &ct_s->v, &ct->v), mismatch));
	PVDA_ASSERT(PVDA_EQ(int, pvda_glwe_copy(small, &ct_s->v, &ct->v), mismatch));
	PVDA_ASSERT(PVDA_EQ(int, pvda_glwe_decrypt(c.module, &dec->v, c.sk_prep, &ct_s->v), mismatch));
	PVDA_ASSERT(PVDA_EQ(int, pvda_glwe_encrypt(small, rng, &ct_s->v, c.sk_prep, &dec_s->v, &c.noise), mismatch));
	PVDA_ASSERT(PVDA_EQ(int, pvda_tnx_to_biv(small, &dec_s->v, m, 0), mismatch));

	pvda_biv_free(dec_s);
	pvda_biv_free(dec);
	pvda_glwe_free(ct_s);
	pvda_glwe_free(ct);
	pvda_tnx_free(got);
	pvda_tnx_free(m_s);
	pvda_tnx_free(m);
	pvda_glwe_sk_prep_free(sk_p);
	pvda_glwe_sk_free(sk);
	pvda_backend_free(small);
	ctx_delete(&c);
}

// =============================================
// |                                           |
// |                   Print                   |
// |                                           |
// =============================================

PVDA_TEST(glwe_print, print_coefs_of_a_known_message)
{
	pvda_test_capture(stdout);
	Ctx c = ctx_new();
	// Noiseless encryption of m = (1/2, 1/4, 0, ...)
	PvdaGlweParams params_val    = pvda_test_glwe_params(GN, GK, GKAPPA, G_LIMBS);
	const PvdaGlweParams* params = &params_val;
	PvdaGlwe* ct                 = pvda_glwe_new(c.module, params);
	PvdaTnx* m                   = &(PvdaTnx){.nn = GN, .ptr = (uint64_t[GN]){UINT64_C(1) << 63, UINT64_C(1) << 62}};
	PVDA_ASSERT(pvda_test_glwe_encrypt_tnx(c.module, &ct->v, c.sk_prep, m, &pvda_test_no_noise) == 0);

	PVDA_ASSERT(PVDA_EQ(int, pvda_test_glwe_print(c.module, &ct->v, c.sk_prep, 3, 0), 0));
	printf("|");
	// shft = 62: the values rounded to 2 bits
	PVDA_ASSERT(PVDA_EQ(int, pvda_test_glwe_print(c.module, &ct->v, c.sk_prep, 2, 62), 0));
	fflush(stdout);
	PVDA_ASSERT_MSG(strcmp(pvda_test_captured(),
	                       "8000000000000000 (-9223372036854775808) 4000000000000000 (4611686018427387904) 0 (0) |"
	                       "8000000000000000 (2)  4000000000000000 (1)  ") == 0,
	                "stdout: %s", pvda_test_captured());

	pvda_glwe_free(ct);
	ctx_delete(&c);
}
