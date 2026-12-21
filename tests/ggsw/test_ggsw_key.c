#include <math.h>
#include <stdint.h>
#include <string.h>

#include "common/math_internal.h"
#include "ggsw_arithmetic.h"
#include "ggsw_ciphertext.h"
#include "ggsw_key.h"
#include "ggsw_params.h"
#include "glwe_arithmetic.h"
#include "glwe_ciphertext.h"
#include "glwe_key.h"
#include "pvda/poly/biv.h"
#include "pvda/poly/univ.h"
#include "pvda_test.h"
#include "test_utils.h"

// Tests of ggsw_key.h. Parameters: N = 256, k = 2, K = 12, l_a = l_b = 4; GGSW with k_tilde = 2, kappa_tilde = 12,
// 12 rows. Normal noise of stdev 2^-40.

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
// |          GLWEGadget -> GGSW KSKs          |
// |                                           |
// =============================================

PVDA_TEST(ggsw_key, ksk_encrypts_minus_each_key_component)
{
	Ctx c                       = ctx_new();
	GGSWCiphertextPrep* ksk[CK] = {0};
	// One pre-allocated, the other allocated by the function
	ksk[1] = new_ggsw_prep(c.module, c.params_ggsw);
	PVDA_ASSERT(PVDA_EQ(int, glwegadget_to_ggsw_ksk_generate(c.module, ksk, c.params_ggsw, c.sk_prep), 0));

	// GLWE(1/4) times ksk[i] decrypts to -s_i / 4
	GLWECiphertext* ct  = new_glwe(c.params_glwe);
	GLWECiphertext* res = new_glwe(c.params_glwe);
	PvdaTnx* m          = &(PvdaTnx){.nn = CN, .ptr = (uint64_t[CN]){UINT64_C(1) << 62}};
	PvdaTnx* got        = &(PvdaTnx){.nn = CN, .ptr = (uint64_t[CN]){0}};
	PVDA_ASSERT(glwe_secret_encrypt_tnx(c.module, ct, c.sk_prep, m) == 0);
	for (int i = 0; i < CK; ++i)
	{
		PVDA_ASSERT((ksk[i]) != NULL);
		PVDA_ASSERT(PVDA_EQ(int, ggsw_external_product(c.module, res, ct, ksk[i]), 0));
		PVDA_ASSERT(glwe_normalize(c.module, res, res) == 0);
		decrypt_tnx(&c, res, got);
		const PvdaZnx* s_i = glwe_sk_extract_poly(c.sk, i);
		for (int p = 0; p < CN; ++p)
			PVDA_ASSERT_MSG(PVDA_LT(u64, pvdai_tnx_get_torus_distance(got->ptr[p], (uint64_t)(-s_i->ptr[p]) << 62),
			                        UINT64_C(1) << 46),
			                "component %d coef %d", i, p);
	}

	delete_glwe(res);
	delete_glwe(ct);
	for (int i = 0; i < CK; ++i) delete_ggsw_prep(ksk[i]);
	ctx_delete(&c);
}
