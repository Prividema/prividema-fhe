#include <math.h>
#include <stdint.h>
#include <string.h>

#include "common/math_internal.h"
#include "pvda/ggsw/ggsw.h"
#include "pvda/ggsw/key.h"
#include "pvda/ggsw/params.h"
#include "pvda/glwe/dft.h"
#include "pvda/glwe/glwe.h"
#include "pvda/glwe/sk.h"
#include "pvda/poly/biv.h"
#include "pvda/poly/univ.h"
#include "pvda_test.h"
#include "test_utils.h"

// Tests of the GGSW keys of key.h. Parameters: N = 256, k = 2, K = 12, l_a = l_b = 4; GGSW with k_tilde = 2, kappa_tilde = 12,
// 12 rows. Normal noise of stdev 2^-40.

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
	PVDA_ASSERT(pvda_backend_set_rng(c->module, PVDA_RNG_CPU, &seed) == 0);
	c->params_glwe = pvda_test_glwe_params(CN, CK, CKAPPA, C_LIMBS);
	c->noise       = (PvdaNoise){PVDA_NOISE_NORMAL, ldexp(1.0, -40)};
	PVDA_ASSERT(pvda_ggsw_params_init(&c->params_ggsw, &c->params_glwe, &c->params_glwe) == 0);
	c->sk      = pvda_glwe_sk_new(&c->params_glwe);
	c->sk_prep = pvda_glwe_sk_prep_new(c->module, &c->params_glwe);
	PVDA_ASSERT(pvda_glwe_sk_sample_ternary(pvda_test_rng(c->module), c->sk) == 0);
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

// =============================================
// |                                           |
// |          Gadget -> GGSW keys              |
// |                                           |
// =============================================

PVDA_TEST(ggsw_key, ksk_encrypts_minus_each_key_component)
{
	Ctx c;
	ctx_init(&c);
	PvdaGgswKsk* ksk = pvda_ggsw_ksk_new(c.module, &c.params_ggsw);
	PVDA_ASSERT(ksk != NULL);
	PVDA_ASSERT(PVDA_EQ(u64, ksk->k, CK));
	PVDA_ASSERT(PVDA_EQ(int, pvda_ggsw_ksk_keygen(c.module, pvda_test_rng(c.module), ksk, c.sk_prep, &c.noise), 0));

	// GLWE(1/4) times ksk[i] decrypts to -s_i / 4
	PvdaGlwe* ct  = pvda_glwe_new(c.module, &c.params_glwe);
	PvdaGlwe* res = pvda_glwe_new(c.module, &c.params_glwe);
	PvdaTnx* m    = &(PvdaTnx){.nn = CN, .ptr = (uint64_t[CN]){UINT64_C(1) << 62}};
	PvdaTnx* got  = &(PvdaTnx){.nn = CN, .ptr = (uint64_t[CN]){0}};
	PVDA_ASSERT(pvda_test_glwe_encrypt_tnx(c.module, &ct->v, c.sk_prep, m, &c.noise) == 0);
	for (int i = 0; i < CK; ++i)
	{
		PVDA_ASSERT(PVDA_EQ(int, pvda_glwe_external_product(c.module, &res->v, &ct->v, ksk->ggsws[i]), 0));
		PVDA_ASSERT(pvda_glwe_normalize(c.module, &res->v, &res->v) == 0);
		decrypt_tnx(&c, &res->v, got);
		const PvdaZnx s_i = pvda_glwe_sk_get_poly(c.sk, (uint64_t)i);
		for (int p = 0; p < CN; ++p)
			PVDA_ASSERT_MSG(PVDA_LT(u64, pvdai_tnx_get_torus_distance(got->ptr[p], (uint64_t)(-s_i.ptr[p]) << 62),
			                        UINT64_C(1) << 46),
			                "component %d coef %d", i, p);
	}

	pvda_glwe_free(res);
	pvda_glwe_free(ct);
	pvda_ggsw_ksk_free(ksk);
	ctx_delete(&c);
}
