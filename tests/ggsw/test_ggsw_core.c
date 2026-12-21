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
#include "glwe_arithmetic.h"
#include "glwe_ciphertext.h"
#include "glwe_key.h"
#include "glwegadget_arithmetic.h"
#include "glwegadget_ciphertext.h"
#include "glwegadget_key.h"
#include "pvda/common/status.h"
#include "pvda/poly/biv.h"
#include "pvda/poly/sample.h"
#include "pvda/poly/univ.h"
#include "pvda_test.h"
#include "test_utils.h"

// Tests of the GGSW / GLWEGadget layer not covered elsewhere: parameters and sizes, views, prepared external
// product, automorphism key collections, single prepared trace expansion and printing.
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
	GLWEParams* params_glwe;
	GGSWParams* params_ggsw;
	GLWESecretKey* sk;
	GLWESecretKeyPrepared* sk_prep;
} Ctx;

static Ctx ctx_new(void)
{
	Ctx c;
	c.module = pvda_test_backend(CN);
	PvdaSeed seed;
	for (int i = 0; i < PVDA_SEED_BYTES; ++i) seed.bytes[i] = (uint8_t)(11 * i + 3);
	PVDA_ASSERT(pvda_backend_set_rng(c.module, PVDA_RNG_CPU, &seed) == 0);
	c.params_glwe = new_glwe_params(CN, CK, CKAPPA, C_LIMBS, ldexp(1.0, -40), NOISE_NORMAL);
	c.params_ggsw = new_ggsw_params(c.params_glwe, CK, CKAPPA, C_LIMBS);
	c.sk          = new_glwe_secret_key(c.params_glwe);
	c.sk_prep     = new_glwe_secret_key_prepared(c.module, c.params_glwe);
	PVDA_ASSERT(glwe_sk_random_ternary(c.module, c.sk) == 0);
	PVDA_ASSERT(glwe_sk_prepare(c.module, c.sk_prep, c.sk) == 0);
	return c;
}

static void ctx_delete(Ctx* c)
{
	delete_glwe_secret_key_prepared(c->sk_prep);
	delete_glwe_secret_key(c->sk);
	delete_ggsw_params(c->params_ggsw);
	delete_glwe_params(c->params_glwe);
	pvda_backend_free(c->module);
}

/** @brief Decrypts ct into TnX. */
static void decrypt_tnx(Ctx* c, const GLWECiphertext* ct, PvdaTnx* out)
{
	PvdaBiv* dec = pvda_biv_new(c->module, glwe_params_l_a(ct->params), ct->params->kappa);
	PVDA_ASSERT(glwe_secret_decrypt(c->module, &dec->v, c->sk_prep, ct) == 0);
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
	GLWEParams* params_glwe = new_glwe_params(CN, CK, CKAPPA, C_LIMBS, 0, NOISE_UNIFORM_POWER_OF_TWO);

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
	PVDA_ASSERT(PVDA_EQ(u64, glwegadget_coef_number(g), 5 * glwe_coef_number(params_glwe)));
	delete_glwegadget_params(g);
	delete_glwegadget_params(NULL);

	delete_glwe_params(params_glwe);
}

// =============================================
// |                                           |
// |                   Views                   |
// |                                           |
// =============================================

PVDA_TEST(ggsw_views, glwe_view_and_as_biv)
{
	Ctx c                = ctx_new();
	GGSWCiphertext* ggsw = new_ggsw(c.params_ggsw);
	uint64_t glwe_coefs  = glwe_coef_number(c.params_glwe);

	// Row (prec_lvl, sk_idx) is GLWE number (prec_lvl - 1) * (k_tilde + 1) + sk_idx
	for (int64_t lvl = 1; lvl <= 4; ++lvl)
		for (int64_t j = 0; j <= CK; ++j)
		{
			GLWECiphertext v = ggsw_glwe_view(ggsw, j, lvl);
			PVDA_ASSERT(PVDA_EQ(ptr, (void*)v.params, c.params_glwe));
			PVDA_ASSERT(PVDA_EQ(ptr, v.vec, ggsw->mat + ((lvl - 1) * (CK + 1) + j) * glwe_coefs));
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
	Ctx c                     = ctx_new();
	GLWEGadgetParams* g       = new_glwegadget_params(c.params_glwe, CKAPPA, 3);
	GLWEGadgetCiphertext* gad = new_glwegadget(g);
	PVDA_ASSERT((gad) != NULL);
	for (uint64_t i = 0; i < glwegadget_coef_number(g); ++i) PVDA_ASSERT(PVDA_EQ(i64, gad->mat[i], 0));
	for (uint64_t i = 1; i <= 3; ++i)
	{
		GLWECiphertext v = glwegadget_glwe_view(gad, i);
		PVDA_ASSERT(PVDA_EQ(ptr, (void*)v.params, c.params_glwe));
		PVDA_ASSERT(PVDA_EQ(ptr, v.vec, gad->mat + (i - 1) * glwe_coef_number(c.params_glwe)));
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
	Ctx c                = ctx_new();
	GGSWParams* bad      = new_ggsw_params(c.params_glwe, CK + 1, CKAPPA, C_LIMBS);
	GGSWCiphertext* ggsw = new_ggsw(bad);
	PvdaZnx* m           = pvda_znx_new(c.params_glwe->nn);
	memset(m->ptr, 0, m->nn * sizeof(*m->ptr));
	PVDA_ASSERT(PVDA_EQ(int, ggsw_secret_encrypt(c.module, ggsw, c.sk_prep, m), PVDA_STATUS_INVALID_ARGUMENT));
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
	Ctx c                      = ctx_new();
	GGSWCiphertext* ggsw       = new_ggsw(c.params_ggsw);
	GGSWCiphertextPrep* prep   = new_ggsw_prep(c.module, c.params_ggsw);
	GLWECiphertext* ct         = new_glwe(c.params_glwe);
	GLWECiphertext* r_unprep   = new_glwe(c.params_glwe);
	GLWECiphertext* r_prep     = new_glwe(c.params_glwe);
	GLWECiphertext* r_from_dft = new_glwe(c.params_glwe);
	GLWECiphertextDFT* r_dft   = new_glwe_dft(c.module, c.params_glwe);
	PvdaZnx* u                 = pvda_znx_new(c.params_glwe->nn);
	PvdaTnx* m                 = &(PvdaTnx){.nn = CN, .ptr = (uint64_t[CN]){0}};
	PvdaTnx* got               = &(PvdaTnx){.nn = CN, .ptr = (uint64_t[CN]){0}};
	PvdaTnx* expected          = &(PvdaTnx){.nn = CN, .ptr = (uint64_t[CN]){0}};
	PVDA_ASSERT((prep) != NULL);

	// u = X^5 - 2: u * m is easy to compute exactly on the torus
	memset(u->ptr, 0, u->nn * sizeof(*u->ptr));
	u->ptr[0] = -2;
	u->ptr[5] = 1;
	PVDA_ASSERT(pvda_tnx_sample_uniform(pvdai_backend_get_rng(c.module), m) == 0);
	for (int p = 0; p < CN; ++p) expected->ptr[p] = -2 * m->ptr[p] + (p >= 5 ? m->ptr[p - 5] : -m->ptr[p - 5 + CN]);

	PVDA_ASSERT(ggsw_secret_encrypt(c.module, ggsw, c.sk_prep, u) == 0);
	PVDA_ASSERT(PVDA_EQ(int, ggsw_prepare(c.module, prep, ggsw), 0));
	PVDA_ASSERT(glwe_secret_encrypt_tnx(c.module, ct, c.sk_prep, m) == 0);

	PVDA_ASSERT(PVDA_EQ(int, ggsw_external_product_unprepared(c.module, r_unprep, ct, ggsw), 0));
	PVDA_ASSERT(PVDA_EQ(int, ggsw_external_product(c.module, r_prep, ct, prep), 0));
	PVDA_ASSERT(PVDA_EQ(int, ggsw_external_product_to_dft(c.module, r_dft, ct, prep), 0));
	PVDA_ASSERT(PVDA_EQ(int, glwe_dft_to_coef(c.module, r_from_dft, r_dft), 0));

	// The three paths compute the same ciphertext
	PVDA_ASSERT(memcmp(r_prep->vec, r_unprep->vec, glwe_params_bytes(c.params_glwe)) == 0);
	PVDA_ASSERT(memcmp(r_prep->vec, r_from_dft->vec, glwe_params_bytes(c.params_glwe)) == 0);

	// And it decrypts to u * m (noise: 12 rows * N coefficients * 2^11 digits * 2^-40 ~ 2^-23)
	PVDA_ASSERT(glwe_normalize(c.module, r_prep, r_prep) == 0);
	decrypt_tnx(&c, r_prep, got);
	for (int p = 0; p < CN; ++p)
		PVDA_ASSERT_MSG(PVDA_LT(u64, pvdai_tnx_get_torus_distance(got->ptr[p], expected->ptr[p]), UINT64_C(1) << 46),
		                "coef %d", p);

	pvda_znx_free(u);
	delete_glwe_dft(r_dft);
	delete_glwe(r_from_dft);
	delete_glwe(r_prep);
	delete_glwe(r_unprep);
	delete_glwe(ct);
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
	Ctx c                                     = ctx_new();
	GLWEGadgetParams* g                       = new_glwegadget_params(c.params_glwe, CKAPPA, 2);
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
	Ctx c               = ctx_new();
	GLWEGadgetParams* g = new_glwegadget_params(c.params_glwe, CKAPPA, 2);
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
	GLWEParams* params_glwe        = new_glwe_params(256, 1, 19, 30, 0, NOISE_UNIFORM_POWER_OF_TWO);
	GLWEGadgetParams* g            = new_glwegadget_params(params_glwe, 19, 2);
	GLWESecretKey* sk              = new_glwe_secret_key(params_glwe);
	GLWESecretKeyPrepared* sk_prep = new_glwe_secret_key_prepared(module, params_glwe);
	PVDA_ASSERT(glwe_sk_random_binary(module, sk) == 0);
	PVDA_ASSERT(glwe_sk_prepare(module, sk_prep, sk) == 0);

	GLWEAutomorphismKeyCollection* keys = new_automorphism_key_collection(2 * 256);
	for (uint64_t i = 1; (1ULL << i) <= 256; ++i)
	{
		int64_t p                = 256 / (1LL << (i - 1)) + 1;
		GLWEAutomorphismKey* key = new_automorphism_key(module, g);
		PVDA_ASSERT(PVDA_EQ(int, glwe_automorphism_key_generate(module, key, sk_prep, (int)p), 0));
		glwegadget_key_collection_put_key(keys, key, p);
	}

	enum { BUND = 3 };
	PvdaZnx* m         = pvda_znx_new(params_glwe->nn);
	GLWECiphertext* ct = new_glwe(params_glwe);
	memset(m->ptr, 0, m->nn * sizeof(*m->ptr));
	m->ptr[0] = 1, m->ptr[1] = -1, m->ptr[2] = 1;
	PVDA_ASSERT(glwegadget_packed_secret_encrypt(module, ct, g, sk_prep, m, BUND) == 0);

	// Separate prepared gadgets, and one gadget of depth BUND * l_tilde
	GLWEGadgetCiphertextPrep* sep[BUND] = {0};
	sep[0]                              = new_glwegadget_prep(module, g);
	PVDA_ASSERT(PVDA_EQ(int, packed_glwegadget_trace_expand_prepared(module, sep, BUND, 2, ct, keys), 0));
	GLWEGadgetParams* big_params     = new_glwegadget_params(params_glwe, 19, BUND * 2);
	GLWEGadgetCiphertextPrep* single = new_glwegadget_prep(module, big_params);
	PVDA_ASSERT(PVDA_EQ(int, packed_glwegadget_trace_expand_prepared_single(module, single, g, BUND, 2, ct, keys), 0));

	// Half product with a vector that is non-zero only on block r selects gadget r
	PvdaBiv* a_small   = pvda_biv_new(module, 2, params_glwe->kappa);
	PvdaBiv* a_big     = pvda_biv_new(module, BUND * 2, params_glwe->kappa);
	GLWECiphertext* r1 = new_glwe(params_glwe);
	GLWECiphertext* r2 = new_glwe(params_glwe);
	PVDA_ASSERT(pvda_biv_sample_uniform_pow2(module, pvdai_backend_get_rng(module), &a_small->v, 19) == 0);
	for (int r = 0; r < BUND; ++r)
	{
		memset(a_big->v.ptr, 0, BUND * 2 * 256 * sizeof(int64_t));
		memcpy(a_big->v.ptr + r * 2 * 256, a_small->v.ptr, 2 * 256 * sizeof(int64_t));
		PVDA_ASSERT(PVDA_EQ(int, glwegadget_half_prod(module, r1, sep[r], &a_small->v), 0));
		PVDA_ASSERT(PVDA_EQ(int, glwegadget_half_prod(module, r2, single, &a_big->v), 0));
		PVDA_ASSERT_MSG(memcmp(r1->vec, r2->vec, glwe_params_bytes(params_glwe)) == 0, "gadget %d", r);
	}

	delete_glwe(r2);
	delete_glwe(r1);
	pvda_biv_free(a_big);
	pvda_biv_free(a_small);
	delete_glwegadget_prep(single);
	delete_glwegadget_params(big_params);
	for (int r = 0; r < BUND; ++r) delete_glwegadget_prep(sep[r]);
	delete_glwe(ct);
	pvda_znx_free(m);
	delete_automorphism_key_collection(keys, 1);
	delete_glwe_secret_key_prepared(sk_prep);
	delete_glwe_secret_key(sk);
	delete_glwegadget_params(g);
	delete_glwe_params(params_glwe);
	pvda_backend_free(module);
}

// =============================================
// |                                           |
// |                   Print                   |
// |                                           |
// =============================================

PVDA_TEST(glwegadget_print, print_coefs_gad)
{
	pvda_test_capture_stdout();
	Ctx c                     = ctx_new();
	GLWEGadgetParams* g       = new_glwegadget_params(c.params_glwe, CKAPPA, 2);
	GLWEGadgetCiphertext* gad = new_glwegadget(g);
	// The zero gadget decrypts to 0 at every level
	PVDA_ASSERT(PVDA_EQ(int, print_coefs_gad(c.module, gad, c.sk_prep, 2), 0));
	fflush(stdout);
	PVDA_ASSERT_MSG(
	    strcmp(pvda_test_captured_stdout(), "Gadget lvl 000: 0 (0) 0 (0) \nGadget lvl 001: 0 (0) 0 (0) \n") == 0,
	    "stdout: %s", pvda_test_captured_stdout());
	delete_glwegadget(gad);
	delete_glwegadget_params(g);
	ctx_delete(&c);
}
