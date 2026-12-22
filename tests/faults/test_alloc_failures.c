#include <math.h>
#include <stdint.h>
#include <string.h>

#include "alloc_faults.h"
#include "pvda/common/status.h"
#include "pvda/ggsw/expand.h"
#include "pvda/ggsw/gadget.h"
#include "pvda/ggsw/ggsw.h"
#include "pvda/ggsw/key.h"
#include "pvda/ggsw/params.h"
#include "pvda/glwe/dft.h"
#include "pvda/glwe/glwe.h"
#include "pvda/glwe/sk.h"
#include "pvda/hebits/cmux.h"
#include "pvda/hefp/encoder.h"
#include "pvda/heint/encoder.h"
#include "pvda/poly/biv.h"
#include "pvda/poly/sample.h"
#include "pvda/poly/univ.h"
#include "pvda_test.h"
#include "test_utils.h"

// Every allocation the library makes in an operation fails in turn. The operation must return PVDA_STATUS_ALLOC, or NULL for a
// constructor, free what it allocated, and work again afterwards.

#define N               32
#define K               2
#define BASE            9
#define L               4
#define T               193  // prime, 1 mod 2N

#define ASSERT_OK(call) PVDA_ASSERT(PVDA_EQ(int, (call), PVDA_STATUS_OK))

/** @brief One valid object of every type. */
typedef struct
{
	PvdaBackend *be, *other;
	PvdaRng* rng;
	PvdaNoise noise;
	PvdaGlweParams glwe;
	PvdaGgswParams ggsw;
	PvdaGadgetParams gadget, two_gadgets;
	PvdaBiv *biv, *biv2, *foreign;
	PvdaZnx* znx;
	PvdaTnx* tnx;
	PvdaRnx* rnx;
	PvdaZnxMp* mp;
	PvdaZnxDft* znx_dft;
	PvdaZnxPrep* znx_prep;
	PvdaBivDft* biv_dft;
	PvdaBivPrep* biv_prep;
	PvdaGlweSk* sk;
	PvdaGlweSkPrep* sk_prep;
	PvdaGlwe *ct, *ct2, *foreign_ct;
	PvdaGlweDft* ct_dft;
	PvdaGgsw *g, *g2;
	PvdaGgswPrep *g_prep, *g_prep2;
	PvdaGadget *d, *d2;
	PvdaGadgetPrep *d_prep, *d_prep_two;
	PvdaKsk* ksk;
	PvdaAutokey* autokey;
	PvdaAutokeySet* keys;
	PvdaGgswKsk* ggsw_ksk;
	PvdaHefpEncoder* hefp;
	PvdaHeintEncoder* heint;
	PvdaComplex complex_slots[N / 2];
	uint64_t slots[N];
} Ctx;

static void ctx_init(Ctx* c)
{
	memset(c, 0, sizeof(*c));
	c->be    = pvda_test_backend(N);
	c->other = pvda_test_backend(N);
	c->rng   = pvda_rng_new(PVDA_RNG_CPU, NULL);
	c->noise = (PvdaNoise){PVDA_NOISE_NORMAL, ldexp(1.0, -30)};
	PVDA_ASSERT(c->be && c->other && c->rng);
	pvda_test_alloc_hook(c->be);
	c->glwe = pvda_test_glwe_params(N, K, BASE, L * (K + 1));
	ASSERT_OK(pvda_ggsw_params_init(&c->ggsw, &c->glwe, &c->glwe));
	ASSERT_OK(pvda_gadget_params_init(&c->gadget, &c->glwe, BASE, L));
	ASSERT_OK(pvda_gadget_params_init(&c->two_gadgets, &c->glwe, BASE, 2 * L));

	c->biv        = pvda_biv_new(c->be, L, BASE);
	c->biv2       = pvda_biv_new(c->be, L, BASE);
	c->foreign    = pvda_biv_new(c->other, L, BASE);
	c->znx        = pvda_znx_new(N);
	c->tnx        = pvda_tnx_new(N);
	c->rnx        = pvda_rnx_new(N);
	c->mp         = pvda_znx_mp_new(N, 2);
	c->znx_dft    = pvda_znx_dft_new(c->be);
	c->znx_prep   = pvda_znx_prep_new(c->be);
	c->biv_dft    = pvda_biv_dft_new(c->be, L);
	c->biv_prep   = pvda_biv_prep_new(c->be, L);
	c->sk         = pvda_glwe_sk_new(&c->glwe);
	c->sk_prep    = pvda_glwe_sk_prep_new(c->be, &c->glwe);
	c->ct         = pvda_glwe_new(c->be, &c->glwe);
	c->ct2        = pvda_glwe_new(c->be, &c->glwe);
	c->foreign_ct = pvda_glwe_new(c->other, &c->glwe);
	c->ct_dft     = pvda_glwe_dft_new(c->be, &c->glwe);
	c->g          = pvda_ggsw_new(c->be, &c->ggsw);
	c->g2         = pvda_ggsw_new(c->be, &c->ggsw);
	c->g_prep     = pvda_ggsw_prep_new(c->be, &c->ggsw);
	c->g_prep2    = pvda_ggsw_prep_new(c->be, &c->ggsw);
	c->d          = pvda_gadget_new(c->be, &c->gadget);
	c->d2         = pvda_gadget_new(c->be, &c->gadget);
	c->d_prep     = pvda_gadget_prep_new(c->be, &c->gadget);
	c->d_prep_two = pvda_gadget_prep_new(c->be, &c->two_gadgets);
	c->ksk        = pvda_ksk_new(c->be, &c->gadget);
	c->autokey    = pvda_autokey_new(c->be, &c->gadget);
	c->keys       = pvda_autokey_set_new(2 * N);
	c->ggsw_ksk   = pvda_ggsw_ksk_new(c->be, &c->ggsw);
	c->hefp       = pvda_hefp_encoder_new(N);
	c->heint      = pvda_heint_encoder_new(N, T);
	PVDA_ASSERT(c->biv && c->biv2 && c->foreign && c->znx && c->tnx && c->rnx && c->mp);
	PVDA_ASSERT(c->znx_dft && c->znx_prep && c->biv_dft && c->biv_prep && c->sk && c->sk_prep);
	PVDA_ASSERT(c->ct && c->ct2 && c->foreign_ct && c->ct_dft && c->g && c->g2 && c->g_prep && c->g_prep2);
	PVDA_ASSERT(c->d && c->d2 && c->d_prep && c->d_prep_two && c->ksk && c->autokey && c->keys && c->ggsw_ksk);
	PVDA_ASSERT(c->hefp && c->heint);

	ASSERT_OK(pvda_glwe_sk_sample_ternary(c->rng, c->sk));
	ASSERT_OK(pvda_glwe_sk_prepare(c->be, c->sk_prep, c->sk));
	ASSERT_OK(pvda_znx_sample_ternary(c->rng, c->znx));
	ASSERT_OK(pvda_znx_coef_to_dft(c->be, c->znx_dft, c->znx));
	ASSERT_OK(pvda_znx_coef_to_prep(c->be, c->znx_prep, c->znx));
	ASSERT_OK(pvda_biv_coef_to_dft(c->be, c->biv_dft, &c->biv->v, L));
	ASSERT_OK(pvda_biv_coef_to_prep(c->be, c->biv_prep, &c->biv->v, L));
	ASSERT_OK(pvda_glwe_coef_to_dft(c->be, c->ct_dft, &c->ct->v));
	ASSERT_OK(pvda_ggsw_prepare(c->be, c->g_prep, c->g));
	ASSERT_OK(pvda_gadget_prepare(c->be, c->d_prep, c->d));
	ASSERT_OK(pvda_ksk_keygen(c->be, c->rng, c->ksk, c->sk_prep, c->sk_prep, &c->noise));
	ASSERT_OK(pvda_autokey_keygen(c->be, c->rng, c->autokey, c->sk_prep, 3, &c->noise));
	ASSERT_OK(pvda_ggsw_ksk_keygen(c->be, c->rng, c->ggsw_ksk, c->sk_prep, &c->noise));
	for (int64_t p = N; p > 2; p /= 2)
	{
		PvdaAutokey* key = pvda_autokey_new(c->be, &c->gadget);
		PVDA_ASSERT(key != NULL);
		ASSERT_OK(pvda_autokey_keygen(c->be, c->rng, key, c->sk_prep, p + 1, &c->noise));
		ASSERT_OK(pvda_autokey_set_add(c->keys, key));
	}
}

static void ctx_free(Ctx* c)
{
	pvda_heint_encoder_free(c->heint);
	pvda_hefp_encoder_free(c->hefp);
	pvda_ggsw_ksk_free(c->ggsw_ksk);
	pvda_autokey_set_free(c->keys);
	pvda_autokey_free(c->autokey);
	pvda_ksk_free(c->ksk);
	pvda_gadget_prep_free(c->d_prep_two);
	pvda_gadget_prep_free(c->d_prep);
	pvda_gadget_free(c->d2);
	pvda_gadget_free(c->d);
	pvda_ggsw_prep_free(c->g_prep2);
	pvda_ggsw_prep_free(c->g_prep);
	pvda_ggsw_free(c->g2);
	pvda_ggsw_free(c->g);
	pvda_glwe_dft_free(c->ct_dft);
	pvda_glwe_free(c->foreign_ct);
	pvda_glwe_free(c->ct2);
	pvda_glwe_free(c->ct);
	pvda_glwe_sk_prep_free(c->sk_prep);
	pvda_glwe_sk_free(c->sk);
	pvda_biv_prep_free(c->be, c->biv_prep);
	pvda_biv_dft_free(c->be, c->biv_dft);
	pvda_znx_prep_free(c->be, c->znx_prep);
	pvda_znx_dft_free(c->be, c->znx_dft);
	pvda_znx_mp_free(c->mp);
	pvda_rnx_free(c->rnx);
	pvda_tnx_free(c->tnx);
	pvda_znx_free(c->znx);
	pvda_biv_free(c->foreign);
	pvda_biv_free(c->biv2);
	pvda_biv_free(c->biv);
	pvda_rng_free(c->rng);
	pvda_backend_free(c->other);
	pvda_backend_free(c->be);
}

typedef struct
{
	const char* name;
	int (*run)(Ctx* c);
} Operation;

/** @brief Makes every allocation of op fail in turn. */
static void check_operation(Ctx* c, const Operation* op)
{
	const int live = pvda_test_alloc_get_live();
	for (int n = 1;; ++n)
	{
		pvda_test_alloc_fail_at(n);
		int status = op->run(c);
		int failed = pvda_test_alloc_has_failed();
		pvda_test_alloc_fail_at(0);
		PVDA_ASSERT_MSG(PVDA_EQ(int, status, failed ? PVDA_STATUS_ALLOC : PVDA_STATUS_OK), "%s, allocation %d",
		                op->name, n);
		PVDA_ASSERT_MSG(PVDA_EQ(int, pvda_test_alloc_get_live(), live), "%s, allocation %d", op->name, n);
		if (!failed)
		{
			PVDA_ASSERT_MSG(n > 1, "%s allocates nothing", op->name);
			return;
		}
	}
}

#define CHECK_OPERATIONS(operations)                                              \
	do                                                                            \
	{                                                                             \
		Ctx c;                                                                    \
		ctx_init(&c);                                                             \
		for (size_t i = 0; i < sizeof(operations) / sizeof((operations)[0]); ++i) \
			check_operation(&c, &(operations)[i]);                                \
		ctx_free(&c);                                                             \
	} while (0)

// =============================================
// |                                           |
// |                Constructors               |
// |                                           |
// =============================================

// A constructor that returns an object, freed at once
#define NEW(name, type, call, free_call)  \
	static int name(Ctx* c)               \
	{                                     \
		(void)c;                          \
		type* x = call;                   \
		if (!x) return PVDA_STATUS_ALLOC; \
		free_call;                        \
		return PVDA_STATUS_OK;            \
	}

NEW(rng_new, PvdaRng, pvda_rng_new(PVDA_RNG_CPU, NULL), pvda_rng_free(x))
NEW(seeded_rng_new, PvdaRng, pvda_rng_new(PVDA_RNG_CPU, &(PvdaSeed){{1}}), pvda_rng_free(x))
NEW(backend_new, PvdaBackend, pvda_backend_new_spqlios(N), pvda_backend_free(x))
NEW(biv_new, PvdaBiv, pvda_biv_new(c->be, L, BASE), pvda_biv_free(x))
NEW(znx_new, PvdaZnx, pvda_znx_new(N), pvda_znx_free(x))
NEW(tnx_new, PvdaTnx, pvda_tnx_new(N), pvda_tnx_free(x))
NEW(rnx_new, PvdaRnx, pvda_rnx_new(N), pvda_rnx_free(x))
NEW(znx_mp_new, PvdaZnxMp, pvda_znx_mp_new(N, 2), pvda_znx_mp_free(x))
NEW(znx_dft_new, PvdaZnxDft, pvda_znx_dft_new(c->be), pvda_znx_dft_free(c->be, x))
NEW(znx_prep_new, PvdaZnxPrep, pvda_znx_prep_new(c->be), pvda_znx_prep_free(c->be, x))
NEW(biv_dft_new, PvdaBivDft, pvda_biv_dft_new(c->be, L), pvda_biv_dft_free(c->be, x))
NEW(biv_prep_new, PvdaBivPrep, pvda_biv_prep_new(c->be, L), pvda_biv_prep_free(c->be, x))
NEW(sk_new, PvdaGlweSk, pvda_glwe_sk_new(&c->glwe), pvda_glwe_sk_free(x))
NEW(sk_prep_new, PvdaGlweSkPrep, pvda_glwe_sk_prep_new(c->be, &c->glwe), pvda_glwe_sk_prep_free(x))
NEW(glwe_new, PvdaGlwe, pvda_glwe_new(c->be, &c->glwe), pvda_glwe_free(x))
NEW(glwe_dft_new, PvdaGlweDft, pvda_glwe_dft_new(c->be, &c->glwe), pvda_glwe_dft_free(x))
NEW(ggsw_new, PvdaGgsw, pvda_ggsw_new(c->be, &c->ggsw), pvda_ggsw_free(x))
NEW(ggsw_prep_new, PvdaGgswPrep, pvda_ggsw_prep_new(c->be, &c->ggsw), pvda_ggsw_prep_free(x))
NEW(gadget_new, PvdaGadget, pvda_gadget_new(c->be, &c->gadget), pvda_gadget_free(x))
NEW(gadget_prep_new, PvdaGadgetPrep, pvda_gadget_prep_new(c->be, &c->gadget), pvda_gadget_prep_free(x))
NEW(ksk_new, PvdaKsk, pvda_ksk_new(c->be, &c->gadget), pvda_ksk_free(x))
NEW(autokey_new, PvdaAutokey, pvda_autokey_new(c->be, &c->gadget), pvda_autokey_free(x))
NEW(autokey_set_new, PvdaAutokeySet, pvda_autokey_set_new(2 * N), pvda_autokey_set_free(x))
NEW(ggsw_ksk_new, PvdaGgswKsk, pvda_ggsw_ksk_new(c->be, &c->ggsw), pvda_ggsw_ksk_free(x))
NEW(hefp_encoder_new, PvdaHefpEncoder, pvda_hefp_encoder_new(N), pvda_hefp_encoder_free(x))
NEW(heint_encoder_new, PvdaHeintEncoder, pvda_heint_encoder_new(N, T), pvda_heint_encoder_free(x))

// An operation on the objects of c
#define RUN(name, call) \
	static int name(Ctx* c) { return call; }
#define OPERATION(name) {#name, name}

PVDA_TEST(alloc_failures, constructors)
{
	static const Operation operations[] = {
	    OPERATION(rng_new),          OPERATION(seeded_rng_new),    OPERATION(backend_new),
	    OPERATION(biv_new),          OPERATION(znx_new),           OPERATION(tnx_new),
	    OPERATION(rnx_new),          OPERATION(znx_mp_new),        OPERATION(znx_dft_new),
	    OPERATION(znx_prep_new),     OPERATION(biv_dft_new),       OPERATION(biv_prep_new),
	    OPERATION(sk_new),           OPERATION(sk_prep_new),       OPERATION(glwe_new),
	    OPERATION(glwe_dft_new),     OPERATION(ggsw_new),          OPERATION(ggsw_prep_new),
	    OPERATION(gadget_new),       OPERATION(gadget_prep_new),   OPERATION(ksk_new),
	    OPERATION(autokey_new),      OPERATION(autokey_set_new),   OPERATION(ggsw_ksk_new),
	    OPERATION(hefp_encoder_new), OPERATION(heint_encoder_new),
	};
	CHECK_OPERATIONS(operations);
}

// =============================================
// |                                           |
// |                Polynomials                |
// |                                           |
// =============================================

RUN(biv_copy, pvda_biv_copy(c->be, &c->biv->v, &c->foreign->v))
RUN(biv_normalize, pvda_biv_normalize(c->be, &c->biv->v, &c->biv2->v))
RUN(rnx_to_biv, pvda_rnx_to_biv(c->be, &c->biv->v, c->rnx, 0))
RUN(tnx_to_biv, pvda_tnx_to_biv(c->be, &c->biv->v, c->tnx, 0))
RUN(znx_to_biv, pvda_znx_to_biv(c->be, &c->biv->v, c->znx, 9))
RUN(mp_to_biv, pvda_znx_mp_to_biv(c->be, &c->biv->v, c->mp, 128))
RUN(biv_to_tnx, pvda_biv_to_tnx(c->be, c->tnx, &c->biv->v, 0))
RUN(biv_to_rnx, pvda_biv_to_rnx(c->be, c->rnx, &c->biv->v, 0))
RUN(biv_to_mp, pvda_biv_to_znx_mp(c->be, c->mp, &c->biv->v, 128))
RUN(biv_to_prep, pvda_biv_coef_to_prep(c->be, c->biv_prep, &c->biv->v, L))
RUN(biv_uniform, pvda_biv_sample_uniform(c->be, c->rng, &c->biv->v))
RUN(biv_uniform_pow2, pvda_biv_sample_uniform_pow2(c->be, c->rng, &c->biv->v, 5))
RUN(biv_normal, pvda_biv_sample_normal(c->be, c->rng, &c->biv->v, 0.1))
RUN(biv_binomial, pvda_biv_sample_binomial(c->be, c->rng, &c->biv->v, 4))
RUN(biv_noise, pvda_biv_sample_noise(c->be, c->rng, &c->biv->v, &c->noise))
RUN(biv_dft_uniform, pvda_biv_dft_sample_uniform_pow2(c->be, c->rng, c->biv_dft, L, 5))

PVDA_TEST(alloc_failures, polynomials)
{
	static const Operation operations[] = {
	    OPERATION(biv_copy),   OPERATION(biv_normalize), OPERATION(rnx_to_biv),  OPERATION(tnx_to_biv),
	    OPERATION(znx_to_biv), OPERATION(mp_to_biv),     OPERATION(biv_to_tnx),  OPERATION(biv_to_rnx),
	    OPERATION(biv_to_mp),  OPERATION(biv_to_prep),   OPERATION(biv_uniform), OPERATION(biv_uniform_pow2),
	    OPERATION(biv_normal), OPERATION(biv_binomial),  OPERATION(biv_noise),   OPERATION(biv_dft_uniform),
	};
	CHECK_OPERATIONS(operations);
}

// =============================================
// |                                           |
// |                    GLWE                   |
// |                                           |
// =============================================

RUN(glwe_copy, pvda_glwe_copy(c->be, &c->ct->v, &c->foreign_ct->v))
RUN(glwe_normalize, pvda_glwe_normalize(c->be, &c->ct->v, &c->ct2->v))
RUN(glwe_mul_poly, pvda_glwe_mul_poly(c->be, &c->ct->v, &c->ct2->v, c->znx_prep))
RUN(glwe_encrypt, pvda_glwe_encrypt(c->be, c->rng, &c->ct->v, c->sk_prep, &c->biv->v, &c->noise))
RUN(glwe_decrypt, pvda_glwe_decrypt(c->be, &c->biv->v, c->sk_prep, &c->ct->v))

PVDA_TEST(alloc_failures, glwe)
{
	static const Operation operations[] = {
	    OPERATION(glwe_copy),    OPERATION(glwe_normalize), OPERATION(glwe_mul_poly),
	    OPERATION(glwe_encrypt), OPERATION(glwe_decrypt),
	};
	CHECK_OPERATIONS(operations);
}

// =============================================
// |                                           |
// |            GGSW, gadgets, keys            |
// |                                           |
// =============================================

RUN(ggsw_encrypt, pvda_ggsw_encrypt(c->be, c->rng, c->g, c->sk_prep, c->znx, &c->noise))
RUN(ggsw_normalize, pvda_ggsw_normalize(c->be, c->g, c->g2))
RUN(ggsw_mul_poly, pvda_ggsw_mul_poly(c->be, c->g, c->g2, c->znx_prep))
RUN(ggsw_prepare, pvda_ggsw_prepare(c->be, c->g_prep2, c->g))
RUN(external_product, pvda_glwe_external_product(c->be, &c->ct->v, &c->ct2->v, c->g_prep))
RUN(external_product_in_place, pvda_glwe_external_product(c->be, &c->ct->v, &c->ct->v, c->g_prep))
RUN(external_product_to_dft, pvda_glwe_external_product_to_dft(c->be, c->ct_dft, &c->ct->v, c->g_prep))
RUN(gadget_encrypt, pvda_gadget_encrypt(c->be, c->rng, c->d, c->sk_prep, c->znx, &c->noise))
RUN(gadget_encrypt_packed,
    pvda_gadget_encrypt_packed(c->be, c->rng, &c->ct->v, &c->gadget, c->sk_prep, c->znx, 2, &c->noise))
RUN(gadget_prepare, pvda_gadget_prepare(c->be, c->d_prep, c->d))
RUN(gadget_product, pvda_biv_gadget_product(c->be, &c->ct->v, &c->biv->v, c->d_prep))
RUN(gadget_product_dft, pvda_biv_dft_gadget_product(c->be, c->ct_dft, c->biv_dft, c->d_prep))
RUN(gadget_product_prep, pvda_biv_prep_gadget_product(c->be, c->ct_dft, c->biv_prep, c->d_prep))
RUN(ksk_keygen, pvda_ksk_keygen(c->be, c->rng, c->ksk, c->sk_prep, c->sk_prep, &c->noise))
RUN(keyswitch, pvda_glwe_keyswitch(c->be, &c->ct->v, &c->ct2->v, c->ksk))
RUN(keyswitch_in_place, pvda_glwe_keyswitch(c->be, &c->ct->v, &c->ct->v, c->ksk))
RUN(ggsw_ksk_keygen, pvda_ggsw_ksk_keygen(c->be, c->rng, c->ggsw_ksk, c->sk_prep, &c->noise))
RUN(autokey_keygen, pvda_autokey_keygen(c->be, c->rng, c->autokey, c->sk_prep, 3, &c->noise))
RUN(automorphism, pvda_glwe_automorphism(c->be, &c->ct->v, &c->ct2->v, c->autokey))
RUN(automorphism_in_place, pvda_glwe_automorphism(c->be, &c->ct->v, &c->ct->v, c->autokey))

PVDA_TEST(alloc_failures, ggsw_and_keys)
{
	static const Operation operations[] = {
	    OPERATION(ggsw_encrypt),
	    OPERATION(ggsw_normalize),
	    OPERATION(ggsw_mul_poly),
	    OPERATION(ggsw_prepare),
	    OPERATION(external_product),
	    OPERATION(external_product_in_place),
	    OPERATION(external_product_to_dft),
	    OPERATION(gadget_encrypt),
	    OPERATION(gadget_encrypt_packed),
	    OPERATION(gadget_prepare),
	    OPERATION(gadget_product),
	    OPERATION(gadget_product_dft),
	    OPERATION(gadget_product_prep),
	    OPERATION(ksk_keygen),
	    OPERATION(keyswitch),
	    OPERATION(keyswitch_in_place),
	    OPERATION(ggsw_ksk_keygen),
	    OPERATION(autokey_keygen),
	    OPERATION(automorphism),
	    OPERATION(automorphism_in_place),
	};
	CHECK_OPERATIONS(operations);
}

// =============================================
// |                                           |
// |                 Expansions                |
// |                                           |
// =============================================

RUN(trace, pvda_glwe_trace(c->be, &c->ct->v, &c->ct2->v, 4, 1, c->keys))
RUN(expand, pvda_glwe_expand(c->be, (PvdaGlweView[2]){c->ct->v, c->ct2->v}, 2, &c->ct->v, c->keys))
RUN(gadget_expand, pvda_gadget_expand(c->be, (PvdaGadget* [2]){c->d, c->d2}, 2, &c->ct->v, c->keys))
RUN(gadget_prep_expand, pvda_gadget_prep_expand(c->be, c->d_prep_two, 2, &c->ct->v, c->keys))
RUN(ggsw_expand, pvda_ggsw_expand(c->be, (PvdaGgsw* [2]){c->g, c->g2}, 2, &c->ct->v, c->keys, c->ggsw_ksk))
RUN(ggsw_prep_expand,
    pvda_ggsw_prep_expand(c->be, (PvdaGgswPrep* [2]){c->g_prep, c->g_prep2}, 2, &c->ct->v, c->keys, c->ggsw_ksk))

PVDA_TEST(alloc_failures, expansions)
{
	static const Operation operations[] = {
	    OPERATION(trace),       OPERATION(expand),           OPERATION(gadget_expand), OPERATION(gadget_prep_expand),
	    OPERATION(ggsw_expand), OPERATION(ggsw_prep_expand),
	};
	CHECK_OPERATIONS(operations);
}

// =============================================
// |                                           |
// |                  Schemes                  |
// |                                           |
// =============================================

RUN(hefp_encode, pvda_hefp_encode(c->be, &c->biv->v, c->hefp, c->complex_slots, N / 2, -4))
RUN(hefp_decode, pvda_hefp_decode(c->be, c->complex_slots, c->hefp, &c->biv->v, N / 2, -4))
RUN(heint_encode, pvda_heint_encode(c->be, &c->biv->v, c->heint, c->slots))
RUN(heint_decode, pvda_heint_decode(c->be, c->slots, c->heint, &c->biv->v))
RUN(cmux, pvda_hebits_cmux(c->be, &c->ct->v, &c->ct->v, &c->ct2->v, c->g_prep, 1))
RUN(cmux_tree, pvda_hebits_cmux_tree(c->be, &c->ct->v, (PvdaGlweView[3]){c->ct->v, c->ct2->v, c->ct->v}, 3,
                                     (const PvdaGgswPrep* [2]){c->g_prep, c->g_prep}, 2))

PVDA_TEST(alloc_failures, schemes)
{
	static const Operation operations[] = {
	    OPERATION(hefp_encode),  OPERATION(hefp_decode), OPERATION(heint_encode),
	    OPERATION(heint_decode), OPERATION(cmux),        OPERATION(cmux_tree),
	};
	CHECK_OPERATIONS(operations);
}
