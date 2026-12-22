#include <inttypes.h>
#include <math.h>
#include <stdint.h>
#include <stdlib.h>
#include <string.h>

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

// Every function that encrypts draws the noise it is given and a uniform mask. Each one encrypts the same message with
// noise and without: the difference of the phases is the noise. The generators have a fixed seed.

#define EN       256
#define EK       2
#define EBASE    12
#define ELIMBS   12
#define EROWS    3
#define MAX_ROWS (EK * ELIMBS)

typedef struct
{
	PvdaBackend* be;
	PvdaGlweParams glwe;
	PvdaGadgetParams gadget;
	PvdaGgswParams ggsw;
	PvdaGlweSkPrep* sk;
	PvdaGlweSkPrep* old_sk;
	PvdaZnx* m;
} Ctx;

static PvdaGlweSkPrep* new_key(const Ctx* c)
{
	PvdaGlweSk* sk      = pvda_glwe_sk_new(&c->glwe);
	PvdaGlweSkPrep* res = pvda_glwe_sk_prep_new(c->be, &c->glwe);
	PVDA_ASSERT(sk && res);
	PVDA_ASSERT(pvda_glwe_sk_sample_ternary(pvda_test_rng(), sk) == 0);
	PVDA_ASSERT(pvda_glwe_sk_prepare(c->be, res, sk) == 0);
	pvda_glwe_sk_free(sk);
	return res;
}

static void ctx_init(Ctx* c)
{
	c->be               = pvda_test_backend(EN);
	const PvdaSeed seed = {{17}};
	pvda_test_set_rng(PVDA_RNG_CPU, &seed);
	c->glwe = pvda_test_glwe_params(EN, EK, EBASE, ELIMBS);
	PVDA_ASSERT(pvda_gadget_params_init(&c->gadget, &c->glwe, EBASE, EROWS) == 0);
	PVDA_ASSERT(pvda_ggsw_params_init(&c->ggsw, &c->glwe, &c->glwe) == 0);
	c->sk     = new_key(c);
	c->old_sk = new_key(c);
	c->m      = pvda_znx_new(EN);
	PVDA_ASSERT(c->m != NULL);
	PVDA_ASSERT(pvda_znx_sample_ternary(pvda_test_rng(), c->m) == 0);
}

static void ctx_delete(Ctx* c)
{
	pvda_znx_free(c->m);
	pvda_glwe_sk_prep_free(c->old_sk);
	pvda_glwe_sk_prep_free(c->sk);
	pvda_backend_free(c->be);
}

// =============================================
// |                                           |
// |          Ciphertexts of an object         |
// |                                           |
// =============================================

/** @brief Fills rows with the ciphertexts of a new object encrypted with noise, and returns their number. */
typedef uint64_t (*EncryptFn)(const Ctx* c, PvdaGlwe** rows, const PvdaNoise* noise);

static uint64_t encrypt_glwe(const Ctx* c, PvdaGlwe** rows, const PvdaNoise* noise)
{
	PvdaBiv* m = pvda_biv_new(c->be, c->glwe.nb_limbs_mask, EBASE);
	PVDA_ASSERT(m != NULL);
	PVDA_ASSERT(pvda_znx_to_biv(c->be, &m->v, c->m, EBASE) == 0);
	for (int i = 0; i < EROWS; ++i)
		PVDA_ASSERT(pvda_glwe_encrypt(c->be, pvda_test_rng(), &rows[i]->v, c->sk, &m->v, noise) == 0);
	pvda_biv_free(m);
	return EROWS;
}

static uint64_t encrypt_gadget(const Ctx* c, PvdaGlwe** rows, const PvdaNoise* noise)
{
	PvdaGadget* a = pvda_gadget_new(c->be, &c->gadget);
	PVDA_ASSERT(a != NULL);
	PVDA_ASSERT(pvda_gadget_encrypt(c->be, pvda_test_rng(), a, c->sk, c->m, noise) == 0);
	for (uint64_t i = 0; i < EROWS; ++i)
	{
		PvdaGlweView row = pvda_gadget_get_row(a, i);
		PVDA_ASSERT(pvda_glwe_copy(c->be, &rows[i]->v, &row) == 0);
	}
	pvda_gadget_free(a);
	return EROWS;
}

static uint64_t encrypt_gadget_packed(const Ctx* c, PvdaGlwe** rows, const PvdaNoise* noise)
{
	for (int i = 0; i < EROWS; ++i)
		PVDA_ASSERT(
		    pvda_gadget_encrypt_packed(c->be, pvda_test_rng(), &rows[i]->v, &c->gadget, c->sk, c->m, 4, noise) == 0);
	return EROWS;
}

static uint64_t encrypt_ggsw(const Ctx* c, PvdaGlwe** rows, const PvdaNoise* noise)
{
	PvdaGgsw* a = pvda_ggsw_new(c->be, &c->ggsw);
	PVDA_ASSERT(a != NULL);
	PVDA_ASSERT(pvda_ggsw_encrypt(c->be, pvda_test_rng(), a, c->sk, c->m, noise) == 0);
	for (uint64_t r = 0; r < ELIMBS; ++r)
	{
		PvdaGlweView row = pvda_ggsw_get_row(a, r % (EK + 1), r / (EK + 1));
		PVDA_ASSERT(pvda_glwe_copy(c->be, &rows[r]->v, &row) == 0);
	}
	pvda_ggsw_free(a);
	return ELIMBS;
}

/** @brief The rows of prepared gadgets: row i is the product by the bivariate whose limb i is 1. */
static uint64_t get_gadget_rows(const Ctx* c, PvdaGlwe** rows, const PvdaKsk* ksk)
{
	for (uint64_t j = 0; j < EK; ++j)
		for (uint64_t i = 0; i < EROWS; ++i)
		{
			PvdaBiv* one = pvda_biv_new(c->be, EROWS, EBASE);
			PVDA_ASSERT(one != NULL);
			pvda_test_biv_set(&one->v, i, 0, 1);
			PVDA_ASSERT(pvda_biv_gadget_product(c->be, &rows[j * EROWS + i]->v, &one->v, ksk->gadgets[j]) == 0);
			pvda_biv_free(one);
		}
	return EK * EROWS;
}

static uint64_t generate_ksk(const Ctx* c, PvdaGlwe** rows, const PvdaNoise* noise)
{
	PvdaKsk* ksk = pvda_ksk_new(c->be, &c->gadget);
	PVDA_ASSERT(ksk != NULL);
	PVDA_ASSERT(pvda_ksk_keygen(c->be, pvda_test_rng(), ksk, c->sk, c->old_sk, noise) == 0);
	uint64_t n = get_gadget_rows(c, rows, ksk);
	pvda_ksk_free(ksk);
	return n;
}

static uint64_t generate_autokey(const Ctx* c, PvdaGlwe** rows, const PvdaNoise* noise)
{
	PvdaAutokey* key = pvda_autokey_new(c->be, &c->gadget);
	PVDA_ASSERT(key != NULL);
	PVDA_ASSERT(pvda_autokey_keygen(c->be, pvda_test_rng(), key, c->sk, 5, noise) == 0);
	uint64_t n = get_gadget_rows(c, rows, key->ksk);
	pvda_autokey_free(key);
	return n;
}

static uint64_t generate_ggsw_ksk(const Ctx* c, PvdaGlwe** rows, const PvdaNoise* noise)
{
	PvdaGgswKsk* ksk = pvda_ggsw_ksk_new(c->be, &c->ggsw);
	PVDA_ASSERT(ksk != NULL);
	PVDA_ASSERT(pvda_ggsw_ksk_keygen(c->be, pvda_test_rng(), ksk, c->sk, noise) == 0);
	for (uint64_t j = 0; j < EK; ++j)
		for (uint64_t r = 0; r < ELIMBS; ++r)
		{
			// Row r is the product by the GLWE whose limb r is 1
			PvdaGlwe* one = pvda_glwe_new(c->be, &c->glwe);
			PVDA_ASSERT(one != NULL);
			PvdaBivView limbs = pvda_glwe_get_biv(&one->v);
			pvda_test_biv_set(&limbs, r, 0, 1);
			PVDA_ASSERT(pvda_glwe_external_product(c->be, &rows[j * ELIMBS + r]->v, &one->v, ksk->ggsws[j]) == 0);
			pvda_glwe_free(one);
		}
	pvda_ggsw_ksk_free(ksk);
	return EK * ELIMBS;
}

static const struct
{
	const char* name;
	EncryptFn encrypt;
} encryptions[] = {
    {"glwe", encrypt_glwe},          {"gadget", encrypt_gadget}, {"packed gadget", encrypt_gadget_packed},
    {"ggsw", encrypt_ggsw},          {"ksk", generate_ksk},      {"autokey", generate_autokey},
    {"ggsw ksk", generate_ggsw_ksk},
};
#define NB_ENCRYPTIONS (sizeof(encryptions) / sizeof(encryptions[0]))

static void new_rows(const Ctx* c, PvdaGlwe** rows)
{
	for (int i = 0; i < MAX_ROWS; ++i)
	{
		rows[i] = pvda_glwe_new(c->be, &c->glwe);
		PVDA_ASSERT(rows[i] != NULL);
	}
}

static void free_rows(PvdaGlwe** rows)
{
	for (int i = 0; i < MAX_ROWS; ++i) pvda_glwe_free(rows[i]);
}

// =============================================
// |                                           |
// |                   Noise                   |
// |                                           |
// =============================================

static void decrypt(const Ctx* c, PvdaTnx* res, const PvdaGlweView* a)
{
	PvdaBiv* dec = pvda_biv_new(c->be, c->glwe.nb_limbs_mask, EBASE);
	PVDA_ASSERT(dec != NULL);
	PVDA_ASSERT(pvda_glwe_decrypt(c->be, &dec->v, c->sk, a) == 0);
	PVDA_ASSERT(pvda_biv_to_tnx(c->be, res, &dec->v, 0) == 0);
	pvda_biv_free(dec);
}

/** @brief Standard deviation of the noise of type, for sigma on the torus. */
static double get_stdev(const PvdaNoise* noise)
{
	const uint64_t precision = EBASE * (ELIMBS / (EK + 1));
	if (noise->type != PVDA_NOISE_UNIFORM_POW2) return pvda_noise_get_stdev(noise, precision);
	return ldexp(1 / sqrt(12.0), (int)ceil(log2(sqrt(3.0) * noise->sigma)));
}

PVDA_TEST(encryption, noise_has_the_requested_deviation)
{
	static const PvdaNoiseType types[] = {PVDA_NOISE_NORMAL, PVDA_NOISE_UNIFORM, PVDA_NOISE_UNIFORM_POW2,
	                                      PVDA_NOISE_BINOMIAL};
	Ctx c;
	ctx_init(&c);
	PvdaGlwe *exact[MAX_ROWS], *noisy[MAX_ROWS];
	new_rows(&c, exact);
	new_rows(&c, noisy);
	PvdaTnx *x = pvda_tnx_new(EN), *y = pvda_tnx_new(EN);
	PVDA_ASSERT(x && y);
	for (size_t f = 0; f < NB_ENCRYPTIONS; ++f)
	{
		uint64_t n = encryptions[f].encrypt(&c, exact, &pvda_test_no_noise);
		for (int t = 0; t < 4; ++t)
		{
			const PvdaNoise noise = {types[t], ldexp(1.0, -40)};
			PVDA_ASSERT(PVDA_EQ(u64, encryptions[f].encrypt(&c, noisy, &noise), n));
			for (uint64_t r = 0; r < n; ++r)
			{
				decrypt(&c, x, &exact[r]->v);
				decrypt(&c, y, &noisy[r]->v);
				double sum = 0;
				for (int i = 0; i < EN; ++i)
				{
					double e = ldexp((double)(int64_t)(y->ptr[i] - x->ptr[i]), -64);
					sum += e * e;
				}
				double ratio = sqrt(sum / EN) / get_stdev(&noise);
				PVDA_ASSERT_MSG(ratio > 0.75 && ratio < 1.25, "%s, noise type %d, row %" PRIu64 ": %g times the stdev",
				                encryptions[f].name, t, r, ratio);
			}
		}
	}
	pvda_tnx_free(x);
	pvda_tnx_free(y);
	free_rows(noisy);
	free_rows(exact);
	ctx_delete(&c);
}

// Two encryptions without noise have the same phase, which is the message exactly
PVDA_TEST(encryption, no_noise_is_exact)
{
	Ctx c;
	ctx_init(&c);
	PvdaGlwe *a[MAX_ROWS], *b[MAX_ROWS];
	new_rows(&c, a);
	new_rows(&c, b);
	PvdaTnx *x = pvda_tnx_new(EN), *y = pvda_tnx_new(EN);
	PVDA_ASSERT(x && y);
	for (size_t f = 0; f < NB_ENCRYPTIONS; ++f)
	{
		uint64_t n = encryptions[f].encrypt(&c, a, &pvda_test_no_noise);
		PVDA_ASSERT(PVDA_EQ(u64, encryptions[f].encrypt(&c, b, &pvda_test_no_noise), n));
		for (uint64_t r = 0; r < n; ++r)
		{
			decrypt(&c, x, &a[r]->v);
			decrypt(&c, y, &b[r]->v);
			PVDA_ASSERT_MSG(memcmp(x->ptr, y->ptr, EN * sizeof(*x->ptr)) == 0, "%s, row %" PRIu64, encryptions[f].name,
			                r);
			if (encryptions[f].encrypt != encrypt_glwe) continue;
			for (int i = 0; i < EN; ++i) PVDA_ASSERT(PVDA_EQ(u64, x->ptr[i], (uint64_t)c.m->ptr[i] << (64 - EBASE)));
		}
	}
	pvda_tnx_free(x);
	pvda_tnx_free(y);
	free_rows(b);
	free_rows(a);
	ctx_delete(&c);
}

// =============================================
// |                                           |
// |                   Masks                   |
// |                                           |
// =============================================

/** @brief Asserts that x looks uniform in [-2^(EBASE-1), 2^(EBASE-1)). */
static void assert_uniform(const int64_t* x, const char* name)
{
	const double base = ldexp(1.0, EBASE);
	double sum = 0, sum2 = 0;
	int odd = 0;
	for (int i = 0; i < EN; ++i)
	{
		double u = ((double)x[i] + 0.5) / base;
		PVDA_ASSERT(u > -0.5 && u < 0.5);
		sum += u;
		sum2 += u * u;
		odd += (int)(x[i] & 1);
	}
	// 6 standard deviations of the mean, of the mean square and of the number of odd values
	PVDA_ASSERT_MSG(fabs(sum / EN) < 6 * sqrt(1.0 / 12 / EN), "%s: mean %g", name, sum / EN);
	PVDA_ASSERT_MSG(fabs(sum2 / EN - 1.0 / 12) < 6 * sqrt(1.0 / 180 / EN), "%s: mean square %g", name, sum2 / EN);
	PVDA_ASSERT_MSG(abs(odd - EN / 2) < 6 * sqrt(EN) / 2, "%s: %d odd values", name, odd);
}

PVDA_TEST(encryption, masks_are_uniform_and_distinct)
{
	Ctx c;
	ctx_init(&c);
	const PvdaNoise noise = {PVDA_NOISE_NORMAL, ldexp(1.0, -40)};
	PvdaGlwe* rows[MAX_ROWS];
	new_rows(&c, rows);
	for (size_t f = 0; f < NB_ENCRYPTIONS; ++f)
	{
		uint64_t n = encryptions[f].encrypt(&c, rows, &noise);
		const int64_t* limbs[MAX_ROWS * ELIMBS];
		uint64_t nb = 0;
		for (uint64_t r = 0; r < n; ++r)
		{
			const int64_t* coefs = pvda_test_glwe_coefs(&rows[r]->v);
			for (uint64_t l = 0; l < ELIMBS; ++l)
				if (l % (EK + 1) < EK) limbs[nb++] = coefs + l * EN;
		}
		for (uint64_t i = 0; i < nb; ++i)
		{
			assert_uniform(limbs[i], encryptions[f].name);
			for (uint64_t j = 0; j < i; ++j)
				PVDA_ASSERT_MSG(memcmp(limbs[i], limbs[j], EN * sizeof(int64_t)) != 0, "%s: repeated mask",
				                encryptions[f].name);
		}
	}
	free_rows(rows);
	ctx_delete(&c);
}
