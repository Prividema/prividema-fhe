#include "random_params.h"

#include <math.h>
#include <stdint.h>
#include <string.h>

#include "common/math_internal.h"
#include "pvda/poly/biv.h"
#include "pvda/poly/univ.h"
#include "pvda_test.h"
#include "test_utils.h"

uint64_t pvda_test_rand_range(uint64_t low, uint64_t high) { return low + pvda_test_rand64() % (high - low + 1); }

uint64_t pvda_test_rand_pow2(uint64_t log2_low, uint64_t log2_high)
{
	return UINT64_C(1) << pvda_test_rand_range(log2_low, log2_high);
}

PvdaGlweParams pvda_test_rand_glwe_params(uint64_t nn, uint64_t max_k, uint64_t log2_base, uint64_t min_bits)
{
	uint64_t k         = pvda_test_rand_range(1, max_k);
	uint64_t body      = (min_bits + log2_base - 1) / log2_base + pvda_test_rand_range(0, 1);
	uint64_t mask_more = pvda_test_rand_range(0, 1);
	return pvda_test_glwe_params(nn, k, log2_base, k * (body + mask_more) + body);
}

PvdaNoise pvda_test_rand_noise(double sigma)
{
	static const PvdaNoiseType types[] = {PVDA_NOISE_UNIFORM_POW2, PVDA_NOISE_UNIFORM, PVDA_NOISE_BINOMIAL,
	                                      PVDA_NOISE_NORMAL};
	return (PvdaNoise){types[pvda_test_rand_range(0, 3)], sigma};
}

void pvda_test_negacyclic_mul(PvdaTnx* res, const PvdaZnx* u, const PvdaTnx* a)
{
	const uint64_t nn = a->nn;
	memset(res->ptr, 0, nn * sizeof(uint64_t));
	for (uint64_t i = 0; i < nn; ++i)
		for (uint64_t j = 0; j < nn; ++j)
		{
			uint64_t t = (uint64_t)u->ptr[i] * a->ptr[j];
			if (i + j < nn)
				res->ptr[i + j] += t;
			else
				res->ptr[i + j - nn] -= t;
		}
}

void pvda_test_automorphism(PvdaTnx* res, const PvdaTnx* a, int64_t p)
{
	const uint64_t nn = a->nn;
	for (uint64_t i = 0; i < nn; ++i)
	{
		uint64_t e = (i * (uint64_t)p) % (2 * nn);
		if (e < nn)
			res->ptr[e] = a->ptr[i];
		else
			res->ptr[e - nn] = 0 - a->ptr[i];
	}
}

double pvda_test_torus_distance(const PvdaTnx* a, const PvdaTnx* b)
{
	uint64_t max = 0;
	for (uint64_t i = 0; i < a->nn; ++i)
	{
		uint64_t d = pvdai_tnx_get_torus_distance(a->ptr[i], b->ptr[i]);
		if (d > max) max = d;
	}
	return ldexp((double)max, -64);
}

PvdaTestKey pvda_test_key_new(uint64_t nn, const PvdaGlweParams* params)
{
	PvdaTestKey key = {.be = pvda_test_backend(nn), .params = *params};
	key.sk          = pvda_glwe_sk_new(params);
	key.prep        = pvda_glwe_sk_prep_new(key.be, params);
	PVDA_ASSERT(key.be && key.sk && key.prep);
	switch (pvda_test_rand_range(0, 2))
	{
		case 0:
			PVDA_ASSERT(pvda_glwe_sk_sample_binary(pvda_test_rng(), key.sk) == 0);
			break;
		case 1:
			PVDA_ASSERT(pvda_glwe_sk_sample_ternary(pvda_test_rng(), key.sk) == 0);
			break;
		default:
			PVDA_ASSERT(pvda_glwe_sk_sample_uniform(pvda_test_rng(), key.sk, 3) == 0);
			break;
	}
	PVDA_ASSERT(pvda_glwe_sk_prepare(key.be, key.prep, key.sk) == 0);

	const double mask_unit = ldexp(1.0, -(int)(params->log2_base * params->nb_limbs_mask));
	const double body_unit = ldexp(1.0, -(int)(params->log2_base * params->nb_limbs_body));
	const uint64_t draw    = pvda_test_rand_range(0, 5);
	key.noise              = pvda_test_rand_noise(draw == 5 ? 0 : ldexp(mask_unit, (int)draw));
	// The message is rounded to the limbs of the mask, the sum to those of the body, and the results to 2^-64
	key.max_err = 8.5 * key.noise.sigma + 2 * mask_unit + body_unit + ldexp(1.0, -60);
	key.stdev   = key.noise.sigma + mask_unit + body_unit;
	return key;
}

void pvda_test_key_free(PvdaTestKey* key)
{
	pvda_glwe_sk_prep_free(key->prep);
	pvda_glwe_sk_free(key->sk);
	pvda_backend_free(key->be);
}

PvdaGlwe* pvda_test_key_encrypt(const PvdaTestKey* key, const PvdaTnx* m)
{
	PvdaGlwe* ct = pvda_glwe_new(key->be, &key->params);
	PVDA_ASSERT(ct != NULL);
	PVDA_ASSERT(PVDA_EQ(int, pvda_test_glwe_encrypt_tnx(key->be, &ct->v, key->prep, m, &key->noise), 0));
	return ct;
}

void pvda_test_key_check(const PvdaTestKey* key, const PvdaGlweView* a, const PvdaTnx* expected, double max_err)
{
	PvdaBiv* dec = pvda_biv_new(key->be, a->params.nb_limbs_mask, a->params.log2_base);
	PvdaTnx* got = pvda_tnx_new(a->params.nn);
	PVDA_ASSERT(dec && got);
	PVDA_ASSERT(PVDA_EQ(int, pvda_glwe_decrypt(key->be, &dec->v, key->prep, a), 0));
	PVDA_ASSERT(PVDA_EQ(int, pvda_biv_to_tnx(key->be, got, &dec->v, 0), 0));
	// A larger bound would accept wrong messages
	PVDA_ASSERT(PVDA_LT(dbl, max_err, 0.05));
	PVDA_ASSERT_MSG(PVDA_LE(dbl, pvda_test_torus_distance(got, expected), max_err),
	                "nn %d, k %d, base %d, limbs %d and %d", (int)a->params.nn, (int)a->params.k,
	                (int)a->params.log2_base, (int)a->params.nb_limbs_mask, (int)a->params.nb_limbs_body);
	pvda_tnx_free(got);
	pvda_biv_free(dec);
}
