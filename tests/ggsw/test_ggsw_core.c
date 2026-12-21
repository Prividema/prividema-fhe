#include <math.h>
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#include "adapter/backend_internal.h"
#include "common/log_internal.h"
#include "common/math_internal.h"
#include "ggsw_arithmetic.h"
#include "ggsw_ciphertext.h"
#include "ggsw_key.h"
#include "ggsw_params.h"
#include "glwegadget_arithmetic.h"
#include "glwegadget_ciphertext.h"
#include "glwegadget_key.h"
#include "pvda/common/status.h"
#include "pvda/glwe/dft.h"
#include "pvda/glwe/glwe.h"
#include "pvda/glwe/sk.h"
#include "pvda/poly/biv.h"
#include "pvda/poly/sample.h"
#include "pvda/poly/univ.h"
#include "pvda_test.h"
#include "test_utils.h"

// Tests of the GGSW / GLWEGadget layer not covered elsewhere: parameters and sizes, views, prepared external
// product, automorphism key collections, single prepared trace expansion.
//
// Parameters: N = 256, k = 2, K = 12, l_a = l_b = 4; GGSW with k_tilde = 2, kappa_tilde = 12, 12 rows
// (l_tilde_a = l_tilde_b = 4). Normal noise of stdev 2^-40.

#define CN      256
#define CK      2
#define CKAPPA  12
#define C_LIMBS 12

typedef struct
{
	PvdaBackend* module;
	PvdaGlweParams params_glwe;
	PvdaNoise noise;
	GGSWParams* params_ggsw;
	PvdaGlweSk* sk;
	PvdaGlweSkPrep* sk_prep;
} Ctx;

/** @brief Initializes c in place: c->params_ggsw points to c->params_glwe. */
static void ctx_init(Ctx* c)
{
	c->module = pvda_test_backend(CN);
	PvdaSeed seed;
	for (int i = 0; i < PVDA_SEED_BYTES; ++i) seed.bytes[i] = (uint8_t)(11 * i + 3);
	PVDA_ASSERT(pvda_backend_set_rng(c->module, PVDA_RNG_CPU, &seed) == 0);
	c->params_glwe = pvda_test_glwe_params(CN, CK, CKAPPA, C_LIMBS);
	c->noise       = (PvdaNoise){PVDA_NOISE_NORMAL, ldexp(1.0, -40)};
	c->params_ggsw = new_ggsw_params(&c->params_glwe, CK, CKAPPA, C_LIMBS);
	c->sk          = pvda_glwe_sk_new(&c->params_glwe);
	c->sk_prep     = pvda_glwe_sk_prep_new(c->module, &c->params_glwe);
	PVDA_ASSERT(pvda_glwe_sk_sample_ternary(pvda_test_rng(c->module), c->sk) == 0);
	PVDA_ASSERT(pvda_glwe_sk_prepare(c->module, c->sk_prep, c->sk) == 0);
}

static void ctx_delete(Ctx* c)
{
	pvda_glwe_sk_prep_free(c->sk_prep);
	pvda_glwe_sk_free(c->sk);
	delete_ggsw_params(c->params_ggsw);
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

// =============================================
// |                                           |
// |            Parameters and sizes           |
// |                                           |
// =============================================

PVDA_TEST(ggsw_params, derived_sizes)
{
	PvdaGlweParams params_glwe_val    = pvda_test_glwe_params(CN, CK, CKAPPA, C_LIMBS);
	const PvdaGlweParams* params_glwe = &params_glwe_val;

	// 3 * 4 - 1 = 11 rows: l_tilde_a = 4, l_tilde_b = 3
	GGSWParams* p = new_ggsw_params(params_glwe, CK, 7, 11);
	PVDA_ASSERT((p) != NULL);
	PVDA_ASSERT(PVDA_EQ(ptr, (void*)p->params_glwe, params_glwe));
	PVDA_ASSERT(PVDA_EQ(u64, p->k_tilde, CK));
	PVDA_ASSERT(PVDA_EQ(u64, p->kappa_tilde, 7));
	PVDA_ASSERT(PVDA_EQ(u64, ggsw_num_rows(p), 11));
	PVDA_ASSERT(PVDA_EQ(u64, ggsw_params_l_tilde_a(p), 4));
	PVDA_ASSERT(PVDA_EQ(u64, ggsw_params_l_tilde_b(p), 3));
	PVDA_ASSERT(PVDA_EQ(u64, ggsw_total_n_glwe_limbs(p), 11 * C_LIMBS));
	PVDA_ASSERT(PVDA_EQ(u64, ggsw_coef_number(p), 11 * C_LIMBS * CN));
	PVDA_ASSERT(PVDA_EQ(u64, ggsw_bytes(p), 11 * C_LIMBS * CN * sizeof(int64_t)));
	delete_ggsw_params(p);
	delete_ggsw_params(NULL);

	GLWEGadgetParams* g = new_glwegadget_params(params_glwe, 9, 5);
	PVDA_ASSERT((g) != NULL);
	PVDA_ASSERT(PVDA_EQ(ptr, (void*)g->params_glwe, params_glwe));
	PVDA_ASSERT(PVDA_EQ(u64, g->kappa_tilde, 9));
	PVDA_ASSERT(PVDA_EQ(u64, g->l_tilde, 5));
	PVDA_ASSERT(PVDA_EQ(u64, glwegadget_coef_number(g), 5 * (params_glwe->nb_limbs * params_glwe->nn)));
	delete_glwegadget_params(g);
	delete_glwegadget_params(NULL);
}

// =============================================
// |                                           |
// |                   Views                   |
// |                                           |
// =============================================

PVDA_TEST(ggsw_views, glwe_view_and_as_biv)
{
	Ctx c;
	ctx_init(&c);
	GGSWCiphertext* ggsw = new_ggsw(c.params_ggsw);
	uint64_t glwe_coefs  = (c.params_glwe.nb_limbs * c.params_glwe.nn);

	// Row (prec_lvl, sk_idx) is GLWE number (prec_lvl - 1) * (k_tilde + 1) + sk_idx
	for (int64_t lvl = 1; lvl <= 4; ++lvl)
		for (int64_t j = 0; j <= CK; ++j)
		{
			PvdaGlweView v = ggsw_glwe_view(ggsw, j, lvl);
			PVDA_ASSERT(pvda_glwe_params_is_equal(&v.params, &c.params_glwe));
			PVDA_ASSERT(PVDA_EQ(ptr, v.ptr, ggsw->mat + ((lvl - 1) * (CK + 1) + j) * glwe_coefs));
		}

	PvdaBivView flat = ggsw_as_biv(ggsw);
	PVDA_ASSERT(PVDA_EQ(u64, flat.nn, CN));
	PVDA_ASSERT(PVDA_EQ(u64, flat.nb_limbs, ggsw_total_n_glwe_limbs(c.params_ggsw)));
	PVDA_ASSERT(PVDA_EQ(i64, flat.stride, CN));
	PVDA_ASSERT(PVDA_EQ(ptr, flat.ptr, ggsw->mat));
	for (uint64_t i = 0; i < ggsw_coef_number(c.params_ggsw); ++i) PVDA_ASSERT(PVDA_EQ(i64, ggsw->mat[i], 0));

	delete_ggsw(ggsw);
	delete_ggsw(NULL);
	ctx_delete(&c);
}

PVDA_TEST(glwegadget_views, glwe_view)
{
	Ctx c;
	ctx_init(&c);
	GLWEGadgetParams* g       = new_glwegadget_params(&c.params_glwe, CKAPPA, 3);
	GLWEGadgetCiphertext* gad = new_glwegadget(g);
	PVDA_ASSERT((gad) != NULL);
	for (uint64_t i = 0; i < glwegadget_coef_number(g); ++i) PVDA_ASSERT(PVDA_EQ(i64, gad->mat[i], 0));
	for (uint64_t i = 1; i <= 3; ++i)
	{
		PvdaGlweView v = glwegadget_glwe_view(gad, i);
		PVDA_ASSERT(pvda_glwe_params_is_equal(&v.params, &c.params_glwe));
		PVDA_ASSERT(PVDA_EQ(ptr, v.ptr, gad->mat + (i - 1) * (c.params_glwe.nb_limbs * c.params_glwe.nn)));
	}
	delete_glwegadget(gad);
	delete_glwegadget(NULL);
	delete_glwegadget_params(g);
	ctx_delete(&c);
}

// =============================================
// |                                           |
// |             Encryption checks             |
// |                                           |
// =============================================

PVDA_TEST(ggsw_encrypt, rejects_k_tilde_greater_than_k)
{
	Ctx c;
	ctx_init(&c);
	GGSWParams* bad      = new_ggsw_params(&c.params_glwe, CK + 1, CKAPPA, C_LIMBS);
	GGSWCiphertext* ggsw = new_ggsw(bad);
	PvdaZnx* m           = pvda_znx_new(c.params_glwe.nn);
	memset(m->ptr, 0, m->nn * sizeof(*m->ptr));
	PVDA_ASSERT(
	    PVDA_EQ(int, ggsw_secret_encrypt(c.module, ggsw, c.sk_prep, m, &c.noise), PVDA_STATUS_INVALID_ARGUMENT));
	pvda_znx_free(m);
	delete_ggsw(ggsw);
	delete_ggsw_params(bad);
	ctx_delete(&c);
}

// =============================================
// |                                           |
// |         Prepared external product         |
// |                                           |
// =============================================

PVDA_TEST(ggsw_external_product, prepared_matches_unprepared_and_dft_output)
{
	Ctx c;
	ctx_init(&c);
	GGSWCiphertext* ggsw     = new_ggsw(c.params_ggsw);
	GGSWCiphertextPrep* prep = new_ggsw_prep(c.module, c.params_ggsw);
	PvdaGlwe* ct             = pvda_glwe_new(c.module, &c.params_glwe);
	PvdaGlwe* r_unprep       = pvda_glwe_new(c.module, &c.params_glwe);
	PvdaGlwe* r_prep         = pvda_glwe_new(c.module, &c.params_glwe);
	PvdaGlwe* r_from_dft     = pvda_glwe_new(c.module, &c.params_glwe);
	PvdaGlweDft* r_dft       = pvda_glwe_dft_new(c.module, &c.params_glwe);
	PvdaZnx* u               = pvda_znx_new(c.params_glwe.nn);
	PvdaTnx* m               = &(PvdaTnx){.nn = CN, .ptr = (uint64_t[CN]){0}};
	PvdaTnx* got             = &(PvdaTnx){.nn = CN, .ptr = (uint64_t[CN]){0}};
	PvdaTnx* expected        = &(PvdaTnx){.nn = CN, .ptr = (uint64_t[CN]){0}};
	PVDA_ASSERT((prep) != NULL);

	// u = X^5 - 2: u * m is easy to compute exactly on the torus
	memset(u->ptr, 0, u->nn * sizeof(*u->ptr));
	u->ptr[0] = -2;
	u->ptr[5] = 1;
	PVDA_ASSERT(pvda_tnx_sample_uniform(pvda_test_rng(c.module), m) == 0);
	for (int p = 0; p < CN; ++p) expected->ptr[p] = -2 * m->ptr[p] + (p >= 5 ? m->ptr[p - 5] : -m->ptr[p - 5 + CN]);

	PVDA_ASSERT(ggsw_secret_encrypt(c.module, ggsw, c.sk_prep, u, &c.noise) == 0);
	PVDA_ASSERT(PVDA_EQ(int, ggsw_prepare(c.module, prep, ggsw), 0));
	PVDA_ASSERT(pvda_test_glwe_encrypt_tnx(c.module, &ct->v, c.sk_prep, m, &c.noise) == 0);

	PVDA_ASSERT(PVDA_EQ(int, ggsw_external_product_unprepared(c.module, &r_unprep->v, &ct->v, ggsw), 0));
	PVDA_ASSERT(PVDA_EQ(int, ggsw_external_product(c.module, &r_prep->v, &ct->v, prep), 0));
	PVDA_ASSERT(PVDA_EQ(int, ggsw_external_product_to_dft(c.module, r_dft, &ct->v, prep), 0));
	PVDA_ASSERT(PVDA_EQ(int, pvda_glwe_dft_to_coef(c.module, &r_from_dft->v, r_dft), 0));

	// The three paths compute the same ciphertext
	PVDA_ASSERT(memcmp(r_prep->v.ptr, r_unprep->v.ptr, (c.params_glwe.nb_limbs * c.params_glwe.nn * sizeof(int64_t))) ==
	            0);
	PVDA_ASSERT(
	    memcmp(r_prep->v.ptr, r_from_dft->v.ptr, (c.params_glwe.nb_limbs * c.params_glwe.nn * sizeof(int64_t))) == 0);

	// And it decrypts to u * m (noise: 12 rows * N coefficients * 2^11 digits * 2^-40 ~ 2^-23)
	PVDA_ASSERT(pvda_glwe_normalize(c.module, &r_prep->v, &r_prep->v) == 0);
	decrypt_tnx(&c, &r_prep->v, got);
	for (int p = 0; p < CN; ++p)
		PVDA_ASSERT_MSG(PVDA_LT(u64, pvdai_tnx_get_torus_distance(got->ptr[p], expected->ptr[p]), UINT64_C(1) << 46),
		                "coef %d", p);

	pvda_znx_free(u);
	pvda_glwe_dft_free(r_dft);
	pvda_glwe_free(r_from_dft);
	pvda_glwe_free(r_prep);
	pvda_glwe_free(r_unprep);
	pvda_glwe_free(ct);
	delete_ggsw_prep(prep);
	delete_ggsw_prep(NULL);
	delete_ggsw(ggsw);
	ctx_delete(&c);
}

// =============================================
// |                                           |
// |        Automorphism key collections       |
// |                                           |
// =============================================

PVDA_TEST(glwegadget_key, collection_put_get_delete)
{
	Ctx c;
	ctx_init(&c);
	GLWEGadgetParams* g                       = new_glwegadget_params(&c.params_glwe, CKAPPA, 2);
	GLWEAutomorphismKeyCollection* collection = new_automorphism_key_collection(4);
	PVDA_ASSERT((collection) != NULL);
	PVDA_ASSERT(PVDA_EQ(u64, collection->size, 4));
	for (uint64_t i = 0; i < 4; ++i) PVDA_ASSERT((glwegadget_key_collection_get_key(collection, i)) == NULL);

	GLWEAutomorphismKey* k1 = new_automorphism_key(c.module, g);
	GLWEAutomorphismKey* k2 = new_automorphism_key(c.module, g);
	PVDA_ASSERT((k1) != NULL);
	PVDA_ASSERT(PVDA_EQ(int, k1->automorphism_p, -2));  // not generated yet
	PVDA_ASSERT((k1->glwe_ksk) != NULL);
	PVDA_ASSERT(PVDA_EQ(ptr, (void*)k1->glwe_ksk->params, g));

	// Put returns the previous occupant
	PVDA_ASSERT((glwegadget_key_collection_put_key(collection, k1, 1)) == NULL);
	PVDA_ASSERT(PVDA_EQ(ptr, glwegadget_key_collection_put_key(collection, k2, 1), k1));
	PVDA_ASSERT(PVDA_EQ(ptr, glwegadget_key_collection_get_key(collection, 1), k2));
	PVDA_ASSERT((glwegadget_key_collection_put_key(collection, k1, 3)) == NULL);
	PVDA_ASSERT(PVDA_EQ(ptr, glwegadget_key_collection_get_key(collection, 3), k1));

	// Out of range: get gives NULL, put refuses (sentinel -1) and does not store the key
	PVDA_ASSERT((glwegadget_key_collection_get_key(collection, 4)) == NULL);
	PVDA_ASSERT(PVDA_EQ(ptr, glwegadget_key_collection_put_key(collection, k1, 4), (void*)-1));

	// Deleting with the keys returns how many were deleted
	PVDA_ASSERT(PVDA_EQ(u64, delete_automorphism_key_collection(collection, 1), 2));

	// Deleting without the keys deletes none of them
	GLWEAutomorphismKeyCollection* other = new_automorphism_key_collection(2);
	GLWEAutomorphismKey* k3              = new_automorphism_key(c.module, g);
	glwegadget_key_collection_put_key(other, k3, 0);
	PVDA_ASSERT(PVDA_EQ(u64, delete_automorphism_key_collection(other, 0), 0));
	delete_automorphism_key(k3);
	delete_automorphism_key(NULL);

	// Empty collection
	PVDA_ASSERT(PVDA_EQ(u64, delete_automorphism_key_collection(new_automorphism_key_collection(0), 1), 0));
	PVDA_ASSERT(PVDA_EQ(u64, delete_automorphism_key_collection(NULL, 1), 0));

	delete_glwegadget_params(g);
	ctx_delete(&c);
}

PVDA_TEST(glwegadget_key, ksk_allocation)
{
	Ctx c;
	ctx_init(&c);
	GLWEGadgetParams* g = new_glwegadget_params(&c.params_glwe, CKAPPA, 2);
	GLWEKSK* ksk        = new_glwe_ksk(c.module, g);
	PVDA_ASSERT((ksk) != NULL);
	PVDA_ASSERT(PVDA_EQ(ptr, (void*)ksk->params, g));
	for (int i = 0; i < CK; ++i) PVDA_ASSERT((ksk->enc_s[i]) != NULL);
	delete_glwe_ksk(ksk);
	delete_glwe_ksk(NULL);
	delete_glwegadget_params(g);
	ctx_delete(&c);
}

// =============================================
// |                                           |
// |     Single prepared trace expansion       |
// |                                           |
// =============================================

PVDA_TEST(glwegadget_trace_expand, prepared_single_matches_separate_gadgets)
{
	// k = 1 (trace expansion keys), N = 256, K = 19, l_a = 15; gadget l_tilde = 2
	PvdaBackend* module = pvda_test_backend(256);
	PvdaSeed seed       = {{1, 2, 3}};
	PVDA_ASSERT(pvda_backend_set_rng(module, PVDA_RNG_CPU, &seed) == 0);
	PvdaGlweParams params_glwe_val    = pvda_test_glwe_params(256, 1, 19, 30);
	const PvdaGlweParams* params_glwe = &params_glwe_val;
	PvdaNoise noise                   = {PVDA_NOISE_UNIFORM_POW2, 0};
	GLWEGadgetParams* g               = new_glwegadget_params(params_glwe, 19, 2);
	PvdaGlweSk* sk                    = pvda_glwe_sk_new(params_glwe);
	PvdaGlweSkPrep* sk_prep           = pvda_glwe_sk_prep_new(module, params_glwe);
	PVDA_ASSERT(pvda_glwe_sk_sample_binary(pvda_test_rng(module), sk) == 0);
	PVDA_ASSERT(pvda_glwe_sk_prepare(module, sk_prep, sk) == 0);

	GLWEAutomorphismKeyCollection* keys = new_automorphism_key_collection(2 * 256);
	for (uint64_t i = 1; (1ULL << i) <= 256; ++i)
	{
		int64_t p                = 256 / (1LL << (i - 1)) + 1;
		GLWEAutomorphismKey* key = new_automorphism_key(module, g);
		PVDA_ASSERT(PVDA_EQ(int, glwe_automorphism_key_generate(module, key, sk_prep, (int)p, &noise), 0));
		glwegadget_key_collection_put_key(keys, key, p);
	}

	enum { BUND = 3 };
	PvdaZnx* m   = pvda_znx_new(params_glwe->nn);
	PvdaGlwe* ct = pvda_glwe_new(module, params_glwe);
	memset(m->ptr, 0, m->nn * sizeof(*m->ptr));
	m->ptr[0] = 1, m->ptr[1] = -1, m->ptr[2] = 1;
	PVDA_ASSERT(glwegadget_packed_secret_encrypt(module, &ct->v, g, sk_prep, m, BUND, &noise) == 0);

	// Separate prepared gadgets, and one gadget of depth BUND * l_tilde
	GLWEGadgetCiphertextPrep* sep[BUND] = {0};
	sep[0]                              = new_glwegadget_prep(module, g);
	PVDA_ASSERT(PVDA_EQ(int, packed_glwegadget_trace_expand_prepared(module, sep, BUND, 2, &ct->v, keys), 0));
	GLWEGadgetParams* big_params     = new_glwegadget_params(params_glwe, 19, BUND * 2);
	GLWEGadgetCiphertextPrep* single = new_glwegadget_prep(module, big_params);
	PVDA_ASSERT(
	    PVDA_EQ(int, packed_glwegadget_trace_expand_prepared_single(module, single, g, BUND, 2, &ct->v, keys), 0));

	// Half product with a vector that is non-zero only on block r selects gadget r
	PvdaBiv* a_small = pvda_biv_new(module, 2, params_glwe->log2_base);
	PvdaBiv* a_big   = pvda_biv_new(module, BUND * 2, params_glwe->log2_base);
	PvdaGlwe* r1     = pvda_glwe_new(module, params_glwe);
	PvdaGlwe* r2     = pvda_glwe_new(module, params_glwe);
	PVDA_ASSERT(pvda_biv_sample_uniform_pow2(module, pvda_test_rng(module), &a_small->v, 19) == 0);
	for (int r = 0; r < BUND; ++r)
	{
		memset(a_big->v.ptr, 0, BUND * 2 * 256 * sizeof(int64_t));
		memcpy(a_big->v.ptr + r * 2 * 256, a_small->v.ptr, 2 * 256 * sizeof(int64_t));
		PVDA_ASSERT(PVDA_EQ(int, glwegadget_half_prod(module, &r1->v, sep[r], &a_small->v), 0));
		PVDA_ASSERT(PVDA_EQ(int, glwegadget_half_prod(module, &r2->v, single, &a_big->v), 0));
		PVDA_ASSERT_MSG(memcmp(r1->v.ptr, r2->v.ptr, (params_glwe->nb_limbs * params_glwe->nn * sizeof(int64_t))) == 0,
		                "gadget %d", r);
	}

	pvda_glwe_free(r2);
	pvda_glwe_free(r1);
	pvda_biv_free(a_big);
	pvda_biv_free(a_small);
	delete_glwegadget_prep(single);
	delete_glwegadget_params(big_params);
	for (int r = 0; r < BUND; ++r) delete_glwegadget_prep(sep[r]);
	pvda_glwe_free(ct);
	pvda_znx_free(m);
	delete_automorphism_key_collection(keys, 1);
	pvda_glwe_sk_prep_free(sk_prep);
	pvda_glwe_sk_free(sk);
	delete_glwegadget_params(g);
	pvda_backend_free(module);
}
