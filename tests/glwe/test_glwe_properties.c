#include <math.h>
#include <stdint.h>
#include <stdlib.h>
#include <string.h>

#include "pvda/common/status.h"
#include "pvda/glwe/dft.h"
#include "pvda/glwe/glwe.h"
#include "pvda/poly/biv.h"
#include "pvda/poly/sample.h"
#include "pvda/poly/univ.h"
#include "pvda_test.h"
#include "random_params.h"
#include "test_utils.h"

// Properties of GLWE ciphertexts, on random layouts, keys and noises.

#define DRAWS           40

#define ASSERT_OK(call) PVDA_ASSERT(PVDA_EQ(int, (call), PVDA_STATUS_OK))

/** @brief A random key, for a layout of at least 24 bits. */
static PvdaTestKey rand_key(void)
{
	const uint64_t nn     = pvda_test_rand_pow2(1, 7);
	PvdaGlweParams params = pvda_test_rand_glwe_params(nn, 4, pvda_test_rand_range(9, 20), 24);
	return pvda_test_key_new(nn, &params);
}

static PvdaTnx* rand_message(uint64_t nn)
{
	PvdaTnx* m = pvda_tnx_new(nn);
	PVDA_ASSERT(m != NULL);
	ASSERT_OK(pvda_tnx_sample_uniform(pvda_test_rng(), m));
	return m;
}

/** @brief Asserts that a and b have the same coefficients. */
static void assert_same(const PvdaBackend* be, const PvdaGlweView* a, const PvdaGlweView* b)
{
	const size_t bytes = a->params.nb_limbs * a->params.nn * sizeof(int64_t);
	PvdaBivView va = pvda_glwe_get_biv(a), vb = pvda_glwe_get_biv(b);
	int64_t* ha = malloc(bytes);
	int64_t* hb = malloc(bytes);
	PVDA_ASSERT(ha && hb);
	ASSERT_OK(pvda_biv_store(be, ha, &va));
	ASSERT_OK(pvda_biv_store(be, hb, &vb));
	PVDA_ASSERT(memcmp(ha, hb, bytes) == 0);
	free(hb);
	free(ha);
}

PVDA_TEST(glwe_properties, decryption_inverts_encryption)
{
	for (int t = 0; t < DRAWS; ++t)
	{
		PvdaTestKey key = rand_key();
		PvdaTnx* m      = rand_message(key.params.nn);
		PvdaGlwe* ct    = pvda_test_key_encrypt(&key, m);
		pvda_test_key_check(&key, &ct->v, m, key.max_err);
		pvda_glwe_free(ct);
		pvda_tnx_free(m);
		pvda_test_key_free(&key);
	}
}

PVDA_TEST(glwe_properties, linear_combinations)
{
	for (int t = 0; t < DRAWS; ++t)
	{
		PvdaTestKey key   = rand_key();
		const uint64_t nn = key.params.nn;
		PvdaTnx* sum      = pvda_tnx_new(nn);
		PvdaGlwe* acc     = pvda_glwe_new(key.be, &key.params);
		PVDA_ASSERT(sum && acc);

		const uint64_t terms = pvda_test_rand_range(1, 12);
		for (uint64_t i = 0; i < terms; ++i)
		{
			PvdaTnx* m        = rand_message(nn);
			PvdaGlwe* ct      = pvda_test_key_encrypt(&key, m);
			const uint64_t op = pvda_test_rand_range(0, 2);
			for (uint64_t j = 0; j < nn; ++j)
				sum->ptr[j] = op == 0 ? sum->ptr[j] + m->ptr[j]
				            : op == 1 ? sum->ptr[j] - m->ptr[j]
				                      : m->ptr[j] - sum->ptr[j];
			if (op == 0) ASSERT_OK(pvda_glwe_add(key.be, &acc->v, &acc->v, &ct->v));
			if (op != 0) ASSERT_OK(pvda_glwe_sub(key.be, &acc->v, &acc->v, &ct->v));
			if (op == 2) ASSERT_OK(pvda_glwe_neg(key.be, &acc->v, &acc->v));
			pvda_glwe_free(ct);
			pvda_tnx_free(m);
		}
		pvda_test_key_check(&key, &acc->v, sum, (double)terms * key.max_err);
		// Normalizing keeps the message
		ASSERT_OK(pvda_glwe_normalize(key.be, &acc->v, &acc->v));
		pvda_test_key_check(&key, &acc->v, sum, (double)terms * key.max_err);

		pvda_glwe_free(acc);
		pvda_tnx_free(sum);
		pvda_test_key_free(&key);
	}
}

PVDA_TEST(glwe_properties, products_by_a_polynomial)
{
	for (int t = 0; t < DRAWS; ++t)
	{
		PvdaTestKey key   = rand_key();
		const uint64_t nn = key.params.nn;
		PvdaTnx* m        = rand_message(nn);
		PvdaTnx* um       = pvda_tnx_new(nn);
		PvdaZnx* u        = pvda_znx_new(nn);
		PvdaZnxPrep* up   = pvda_znx_prep_new(key.be);
		PvdaGlwe* ct      = pvda_test_key_encrypt(&key, m);
		PvdaGlwe* res     = pvda_glwe_new(key.be, &key.params);
		PvdaGlwe* other   = pvda_glwe_new(key.be, &key.params);
		PvdaGlweDft* dft  = pvda_glwe_dft_new(key.be, &key.params);
		PVDA_ASSERT(um && u && up && res && other && dft);
		ASSERT_OK(pvda_znx_sample_uniform_pow2(pvda_test_rng(), u, 3));
		double norm = 0;
		for (uint64_t i = 0; i < nn; ++i) norm += fabs((double)u->ptr[i]);
		pvda_test_negacyclic_mul(um, u, m);
		ASSERT_OK(pvda_znx_coef_to_prep(key.be, up, u));

		ASSERT_OK(pvda_glwe_mul_poly(key.be, &res->v, &ct->v, up));
		pvda_test_key_check(&key, &res->v, um, (norm + 1) * key.max_err);

		// The products are integers that the DFT computes exactly: both domains give the same limbs
		ASSERT_OK(pvda_glwe_coef_to_dft(key.be, dft, &ct->v));
		ASSERT_OK(pvda_glwe_dft_mul_poly(key.be, dft, dft, up));
		ASSERT_OK(pvda_glwe_dft_to_coef(key.be, &other->v, dft));
		assert_same(key.be, &other->v, &res->v);
		ASSERT_OK(pvda_glwe_dft_add(key.be, dft, dft, dft));
		ASSERT_OK(pvda_glwe_dft_to_coef(key.be, &other->v, dft));
		ASSERT_OK(pvda_glwe_add(key.be, &res->v, &res->v, &res->v));
		assert_same(key.be, &other->v, &res->v);

		pvda_glwe_dft_free(dft);
		pvda_glwe_free(other);
		pvda_glwe_free(res);
		pvda_glwe_free(ct);
		pvda_znx_prep_free(key.be, up);
		pvda_znx_free(u);
		pvda_tnx_free(um);
		pvda_tnx_free(m);
		pvda_test_key_free(&key);
	}
}
