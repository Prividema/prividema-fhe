#include <math.h>
#include <stdint.h>

#include "memory_spy.h"
#include "pvda/ggsw/gadget.h"
#include "pvda/ggsw/ggsw.h"
#include "pvda/ggsw/key.h"
#include "pvda/ggsw/params.h"
#include "pvda/glwe/glwe.h"
#include "pvda/glwe/sk.h"
#include "pvda/poly/biv.h"
#include "pvda/poly/sample.h"
#include "pvda/poly/univ.h"
#include "pvda_test.h"
#include "test_utils.h"

// Backend memory derived from a secret key contains only zeros when it is freed. Host buffers are not checked. The spy
// reads the memory of the backend, which must be accessible to the host.

#define WN      64
#define WK      2
#define WKAPPA  12
#define W_LIMBS 12

typedef struct
{
	PvdaBackend* be;
	PvdaGlweParams glwe;
	PvdaGadgetParams gadget;
	PvdaGgswParams ggsw;
	PvdaNoise noise;
	PvdaGlweSkPrep* sk;
	PvdaZnx* m;
} Ctx;

static void ctx_init(Ctx* c)
{
	c->be = pvda_test_backend_new_host(WN);
	pvda_test_spy_watch(c->be);
	c->glwe  = pvda_test_glwe_params(WN, WK, WKAPPA, W_LIMBS);
	c->noise = (PvdaNoise){PVDA_NOISE_NORMAL, ldexp(1.0, -40)};
	PVDA_ASSERT(pvda_gadget_params_init(&c->gadget, &c->glwe, WKAPPA, 3) == 0);
	PVDA_ASSERT(pvda_ggsw_params_init(&c->ggsw, &c->glwe, &c->glwe) == 0);

	PvdaGlweSk* sk = pvda_glwe_sk_new(&c->glwe);
	PVDA_ASSERT(pvda_glwe_sk_sample_ternary(pvda_test_rng(), sk) == 0);
	c->sk = pvda_glwe_sk_prep_new(c->be, &c->glwe);
	PVDA_ASSERT(pvda_glwe_sk_prepare(c->be, c->sk, sk) == 0);
	pvda_glwe_sk_free(sk);

	c->m = pvda_znx_new(WN);
	PVDA_ASSERT(pvda_znx_sample_ternary(pvda_test_rng(), c->m) == 0);
	pvda_test_spy_reset();
}

static void ctx_delete(Ctx* c)
{
	pvda_znx_free(c->m);
	pvda_glwe_sk_prep_free(c->sk);
	pvda_backend_free(c->be);
}

/** @brief Asserts that all the memory freed since the last reset was wiped, except nb_public coefficient blocks. */
static void assert_wiped(int nb_public)
{
	PvdaTestSpyCount biv = pvda_test_spy_get(PVDA_TEST_SPY_BIV);
	PvdaTestSpyCount dft = pvda_test_spy_get(PVDA_TEST_SPY_DFT);
	PVDA_ASSERT(PVDA_GT(int, biv.wiped, 0));
	PVDA_ASSERT(PVDA_EQ(int, biv.unwiped, nb_public));
	PVDA_ASSERT(PVDA_GT(int, dft.wiped, 0));
	PVDA_ASSERT(PVDA_EQ(int, dft.unwiped, 0));
	pvda_test_spy_reset();
}

PVDA_TEST(secret_wiping, glwe_encrypt_and_decrypt)
{
	Ctx c;
	ctx_init(&c);
	PvdaGlwe* ct = pvda_glwe_new(c.be, &c.glwe);
	PvdaBiv* m   = pvda_biv_new(c.be, c.glwe.nb_limbs_mask, WKAPPA);
	PVDA_ASSERT(pvda_biv_sample_uniform(c.be, pvda_test_rng(), &m->v) == 0);

	PVDA_ASSERT(pvda_glwe_encrypt(c.be, pvda_test_rng(), &ct->v, c.sk, &m->v, &c.noise) == 0);
	assert_wiped(0);
	PVDA_ASSERT(pvda_glwe_decrypt(c.be, &m->v, c.sk, &ct->v) == 0);
	assert_wiped(0);

	pvda_biv_free(m);
	pvda_glwe_free(ct);
	ctx_delete(&c);
}

PVDA_TEST(secret_wiping, gadget_and_ggsw_encrypt)
{
	Ctx c;
	ctx_init(&c);
	PvdaGadget* gadget = pvda_gadget_new(c.be, &c.gadget);
	PvdaGlwe* packed   = pvda_glwe_new(c.be, &c.glwe);
	PvdaGgsw* ggsw     = pvda_ggsw_new(c.be, &c.ggsw);

	PVDA_ASSERT(pvda_gadget_encrypt(c.be, pvda_test_rng(), gadget, c.sk, c.m, &c.noise) == 0);
	assert_wiped(0);
	PVDA_ASSERT(pvda_gadget_encrypt_packed(c.be, pvda_test_rng(), &packed->v, &c.gadget, c.sk, c.m, 4, &c.noise) == 0);
	assert_wiped(0);
	PVDA_ASSERT(pvda_ggsw_encrypt(c.be, pvda_test_rng(), ggsw, c.sk, c.m, &c.noise) == 0);
	assert_wiped(0);

	pvda_ggsw_free(ggsw);
	pvda_glwe_free(packed);
	pvda_gadget_free(gadget);
	ctx_delete(&c);
}

PVDA_TEST(secret_wiping, key_generation)
{
	Ctx c;
	ctx_init(&c);
	PvdaKsk* ksk          = pvda_ksk_new(c.be, &c.gadget);
	PvdaAutokey* autokey  = pvda_autokey_new(c.be, &c.gadget);
	PvdaGgswKsk* ggsw_ksk = pvda_ggsw_ksk_new(c.be, &c.ggsw);

	// Each key generation frees one ciphertext, which is public
	PVDA_ASSERT(pvda_ksk_keygen(c.be, pvda_test_rng(), ksk, c.sk, c.sk, &c.noise) == 0);
	assert_wiped(1);
	PVDA_ASSERT(pvda_autokey_keygen(c.be, pvda_test_rng(), autokey, c.sk, 5, &c.noise) == 0);
	assert_wiped(1);
	PVDA_ASSERT(pvda_ggsw_ksk_keygen(c.be, pvda_test_rng(), ggsw_ksk, c.sk, &c.noise) == 0);
	assert_wiped(1);

	pvda_ggsw_ksk_free(ggsw_ksk);
	pvda_autokey_free(autokey);
	pvda_ksk_free(ksk);
	ctx_delete(&c);
}

PVDA_TEST(secret_wiping, prepared_key)
{
	Ctx c;
	ctx_init(&c);
	PvdaGlweSkPrep* sk = pvda_glwe_sk_prep_new(c.be, &c.glwe);
	PvdaGlweSk* src    = pvda_glwe_sk_new(&c.glwe);
	PVDA_ASSERT(pvda_glwe_sk_sample_ternary(pvda_test_rng(), src) == 0);
	PVDA_ASSERT(pvda_glwe_sk_prepare(c.be, sk, src) == 0);
	pvda_glwe_sk_prep_free(sk);
	PvdaTestSpyCount prep = pvda_test_spy_get(PVDA_TEST_SPY_PREP);
	PVDA_ASSERT(PVDA_EQ(int, prep.wiped, WK));
	PVDA_ASSERT(PVDA_EQ(int, prep.unwiped, 0));
	pvda_glwe_sk_free(src);
	ctx_delete(&c);
}
