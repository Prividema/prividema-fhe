#include <math.h>
#include <stdint.h>
#include <stdlib.h>

#include "common/complex_internal.h"
#include "pvda/adapter/backend.h"
#include "pvda/common/complex.h"
#include "pvda/common/status.h"
#include "pvda/glwe/glwe.h"
#include "pvda/glwe/params.h"
#include "pvda/glwe/sk.h"
#include "pvda/hefp/encoder.h"
#include "pvda/poly/biv.h"
#include "pvda/poly/univ.h"
#include "pvda_test.h"
#include "test_utils.h"

// A ciphertext that carries a scale and a level, built on the public API: a struct that contains the core object.

#define HN      64
#define HK      1
#define HBASE   12
#define HLIMBS  5
#define HSLOTS  (HN / 2)
#define HWEIGHT 20  // plaintext factors are integers, scaled by 2^20

typedef struct
{
	PvdaGlwe* ct;
	int64_t log2_scale;  // the message is 2^log2_scale times the encoded slots
	uint64_t nb_limbs;   // limbs in use, per polynomial
} Scaled;

typedef struct
{
	PvdaBackend* be;
	PvdaHefpEncoder* encoder;
	PvdaGlweParams params;
	PvdaGlweSkPrep* sk;
	PvdaNoise noise;
} Ctx;

/** @brief The limbs in use. */
static PvdaGlweView view_of(const Scaled* a)
{
	PvdaGlweView res = a->ct->v;
	res.params       = pvda_test_glwe_params(HN, HK, HBASE, a->nb_limbs * (HK + 1));
	return res;
}

static Scaled scaled_encrypt(const Ctx* c, const PvdaComplex* slots, int64_t log2_scale)
{
	Scaled res = {pvda_glwe_new(c->be, &c->params), log2_scale, HLIMBS};
	PvdaBiv* m = pvda_biv_new(c->be, HLIMBS, HBASE);
	PVDA_ASSERT(res.ct && m);
	PVDA_ASSERT(pvda_hefp_encode(c->be, &m->v, c->encoder, slots, HSLOTS, log2_scale) == 0);
	PVDA_ASSERT(pvda_glwe_encrypt(c->be, pvda_test_rng(), &res.ct->v, c->sk, &m->v, &c->noise) == 0);
	pvda_biv_free(m);
	return res;
}

static void scaled_decrypt(const Ctx* c, PvdaComplex* slots, const Scaled* a)
{
	const PvdaGlweView v = view_of(a);
	PvdaBiv* m           = pvda_biv_new(c->be, a->nb_limbs, HBASE);
	PVDA_ASSERT(m != NULL);
	PVDA_ASSERT(pvda_glwe_decrypt(c->be, &m->v, c->sk, &v) == 0);
	PVDA_ASSERT(pvda_hefp_decode(c->be, slots, c->encoder, &m->v, HSLOTS, a->log2_scale) == 0);
	pvda_biv_free(m);
}

/** @brief a = a * slots, with the scale multiplied by 2^HWEIGHT. */
static void scaled_mul_plain(const Ctx* c, Scaled* a, const PvdaComplex* slots)
{
	const PvdaGlweView v = view_of(a);
	PvdaBiv* p           = pvda_biv_new(c->be, HLIMBS, HBASE);
	PvdaZnxMp* p_mp      = pvda_znx_mp_new(HN, 1);
	PvdaZnx* p_znx       = pvda_znx_new(HN);
	PvdaZnxPrep* p_prep  = pvda_znx_prep_new(c->be);
	PVDA_ASSERT(p && p_mp && p_znx && p_prep);
	// 2^-10 leaves room for the coefficients, and is multiplied back by the conversion to integers
	PVDA_ASSERT(pvda_hefp_encode(c->be, &p->v, c->encoder, slots, HSLOTS, -10) == 0);
	PVDA_ASSERT(pvda_biv_to_znx_mp(c->be, p_mp, &p->v, HWEIGHT + 10) == 0);
	PVDA_ASSERT(pvda_znx_mp_to_znx(p_znx, p_mp) == 0);
	PVDA_ASSERT(pvda_znx_coef_to_prep(c->be, p_prep, p_znx) == 0);
	PVDA_ASSERT(pvda_glwe_mul_poly(c->be, &v, &v, p_prep) == 0);
	PVDA_ASSERT(pvda_glwe_normalize(c->be, &v, &v) == 0);
	a->log2_scale += HWEIGHT;
	pvda_znx_prep_free(c->be, p_prep);
	pvda_znx_free(p_znx);
	pvda_znx_mp_free(p_mp);
	pvda_biv_free(p);
}

static PvdaComplex* new_slots(void)
{
	PvdaComplex* res = pvda_test_alloc(HSLOTS * sizeof(PvdaComplex));
	for (int i = 0; i < HSLOTS; ++i)
	{
		res[i].re = ldexp((double)(pvda_test_rand64() >> 11), -52) - 1.0;
		res[i].im = ldexp((double)(pvda_test_rand64() >> 11), -52) - 1.0;
	}
	return res;
}

static void assert_slots_near(const PvdaComplex* a, const PvdaComplex* b, double bound)
{
	for (int i = 0; i < HSLOTS; ++i)
		PVDA_ASSERT_MSG(hypot(a[i].re - b[i].re, a[i].im - b[i].im) < bound, "slot %d: (%g, %g) and (%g, %g)", i,
		                a[i].re, a[i].im, b[i].re, b[i].im);
}

PVDA_TEST(hefp_scaled_ciphertext, wraps_a_core_ciphertext)
{
	Ctx c          = {.be = pvda_test_backend(HN), .encoder = pvda_hefp_encoder_new(HN)};
	c.params       = pvda_test_glwe_params(HN, HK, HBASE, HLIMBS * (HK + 1));
	c.noise        = (PvdaNoise){PVDA_NOISE_NORMAL, ldexp(1.0, -56)};
	c.sk           = pvda_glwe_sk_prep_new(c.be, &c.params);
	PvdaGlweSk* sk = pvda_glwe_sk_new(&c.params);
	PVDA_ASSERT(c.be && c.encoder && c.sk && sk);
	PVDA_ASSERT(pvda_glwe_sk_sample_ternary(pvda_test_rng(), sk) == 0);
	PVDA_ASSERT(pvda_glwe_sk_prepare(c.be, c.sk, sk) == 0);

	const PvdaComplex* x = new_slots();
	const PvdaComplex* w = new_slots();
	PvdaComplex got[HSLOTS], expected[HSLOTS];
	Scaled a = scaled_encrypt(&c, x, -30);
	scaled_decrypt(&c, got, &a);
	assert_slots_near(got, x, ldexp(1.0, -15));

	scaled_mul_plain(&c, &a, w);
	PVDA_ASSERT(PVDA_EQ(i64, a.log2_scale, -10));
	for (int i = 0; i < HSLOTS; ++i) expected[i] = pvdai_complex_mul(x[i], w[i]);
	scaled_decrypt(&c, got, &a);
	assert_slots_near(got, expected, ldexp(1.0, -10));

	// Two limbs less: the precision goes from 2^-60 to 2^-36, still far below the scale
	a.nb_limbs -= 2;
	scaled_decrypt(&c, got, &a);
	assert_slots_near(got, expected, ldexp(1.0, -10));

	pvda_glwe_free(a.ct);
	pvda_glwe_sk_free(sk);
	pvda_glwe_sk_prep_free(c.sk);
	pvda_hefp_encoder_free(c.encoder);
	pvda_backend_free(c.be);
}
