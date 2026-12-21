
#include <benchmark/benchmark.h>

#include <cmath>
#include <cstdlib>
#include <cstring>

#include "adapter/backend_internal.h"
#include "utils.hpp"

extern "C" {
#include "common/error_internal.h"
#include "ggsw_arithmetic.h"
#include "ggsw_ciphertext.h"
#include "ggsw_params.h"
#include "glwegadget_arithmetic.h"
#include "glwegadget_key.h"
#include "pvda/adapter/backend.h"
#include "pvda/glwe/dft.h"
#include "pvda/glwe/params.h"
#include "pvda/glwe/sk.h"
#include "pvda/poly/biv.h"
#include "pvda/poly/sample.h"
#include "pvda/poly/univ.h"
}

#include "params.h"

#define D 16  //Number of non-zero coefficients in the GLWE to expand

void test_expand_trace(benchmark::State& state)
{
	PvdaBackend* module                 = pvda_backend_new_spqlios(NBASE);
	PvdaGlweParams params_glwe_val      = bm_glwe_params(NBASE, KBASE, KAPPABASE, NLIMBSBASE);
	const PvdaGlweParams* params_glwe   = &params_glwe_val;
	PvdaNoise noise                     = {PVDA_NOISE_UNIFORM_POW2, SIGMABASE};
	GLWEGadgetParams* params_glwegadget = new_glwegadget_params(params_glwe, KAPPABASE, LBASE);
	noise.sigma                         = 0;

	PvdaGlweSk* sk          = pvda_glwe_sk_new(params_glwe);
	PvdaGlweSkPrep* sk_prep = pvda_glwe_sk_prep_new(module, params_glwe);

	PvdaRnx* m_univ_rnx = pvda_rnx_new(params_glwe->nn);
	PvdaGlwe* glwe_ct   = pvda_glwe_new(module, params_glwe);

	pvda_glwe_sk_sample_uniform(pvdai_backend_get_rng(module), sk, 1);
	pvda_glwe_sk_prepare(module, sk_prep, sk);

	GLWEAutomorphismKeyCollection* auto_key_collection = new_automorphism_key_collection(2 * params_glwe->nn);
	for (uint64_t i = 1; (1ULL << i) <= params_glwe->nn; ++i)
	{
		int64_t p                             = (int64_t)params_glwe->nn / (1LL << (i - 1)) + 1;
		GLWEAutomorphismKey* automorphism_key = new_automorphism_key(module, params_glwegadget);
		glwe_automorphism_key_generate(module, automorphism_key, sk_prep, p, &noise);
		glwegadget_key_collection_put_key(auto_key_collection, automorphism_key, p);
	}
	int bund = D;

	memset(m_univ_rnx->ptr, 0, m_univ_rnx->nn * sizeof(*m_univ_rnx->ptr));

	rnx_random_vec(module, m_univ_rnx, params_glwe);

	bm_glwe_encrypt_rnx(module, &glwe_ct->v, sk_prep, m_univ_rnx, &noise);

	PvdaGlwe** results  = (PvdaGlwe**)calloc(bund, sizeof(PvdaGlwe*));
	PvdaGlweView* views = (PvdaGlweView*)calloc(bund, sizeof(PvdaGlweView));
	for (int i = 0; i < bund; ++i)
	{
		results[i] = pvda_glwe_new(module, params_glwe);
		views[i]   = results[i]->v;
	}

	for (auto _ : state)
	{
		glwe_trace_expand(module, views, bund, &glwe_ct->v, auto_key_collection);

		benchmark::DoNotOptimize(views);
	}

	for (int i = 0; i < bund; ++i)
	{
		pvda_glwe_free(results[i]);
	}
	free(views);
	free(results);

	delete_automorphism_key_collection(auto_key_collection, 1);

	pvda_glwe_sk_free(sk);
	pvda_glwe_sk_prep_free(sk_prep);

	pvda_rnx_free(m_univ_rnx);
	pvda_glwe_free(glwe_ct);

	pvda_backend_free(module);
	delete_glwegadget_params(params_glwegadget);
}

BENCHMARK(test_expand_trace);

void test_hom_trace(benchmark::State& state)
{
	PvdaBackend* module                 = pvda_backend_new_spqlios(NBASE);
	PvdaGlweParams params_glwe_val      = bm_glwe_params(NBASE, KBASE, KAPPABASE, NLIMBSBASE);
	const PvdaGlweParams* params_glwe   = &params_glwe_val;
	PvdaNoise noise                     = {PVDA_NOISE_UNIFORM_POW2, SIGMABASE};
	GLWEGadgetParams* params_glwegadget = new_glwegadget_params(params_glwe, KAPPABASE, LBASE);
	noise.sigma                         = 0;

	PvdaGlweSk* sk          = pvda_glwe_sk_new(params_glwe);
	PvdaGlweSkPrep* sk_prep = pvda_glwe_sk_prep_new(module, params_glwe);

	PvdaRnx* m_univ_rnx = pvda_rnx_new(params_glwe->nn);
	PvdaGlwe* glwe_ct   = pvda_glwe_new(module, params_glwe);

	pvda_glwe_sk_sample_uniform(pvdai_backend_get_rng(module), sk, 1);
	pvda_glwe_sk_prepare(module, sk_prep, sk);

	GLWEAutomorphismKeyCollection* auto_key_collection = new_automorphism_key_collection(2 * params_glwe->nn);
	for (uint64_t i = 1; (1ULL << i) <= params_glwe->nn; ++i)
	{
		int64_t p                             = (int64_t)params_glwe->nn / (1LL << (i - 1)) + 1;
		GLWEAutomorphismKey* automorphism_key = new_automorphism_key(module, params_glwegadget);
		glwe_automorphism_key_generate(module, automorphism_key, sk_prep, p, &noise);
		glwegadget_key_collection_put_key(auto_key_collection, automorphism_key, p);
	}
	int bund = D;

	memset(m_univ_rnx->ptr, 0, m_univ_rnx->nn * sizeof(*m_univ_rnx->ptr));

	rnx_random_vec(module, m_univ_rnx, params_glwe);

	bm_glwe_encrypt_rnx(module, &glwe_ct->v, sk_prep, m_univ_rnx, &noise);

	PvdaGlwe* result;
	result = pvda_glwe_new(module, params_glwe);

	for (auto _ : state)
	{
		glwe_hom_trace(module, &result->v, bund, D / 2, &glwe_ct->v, auto_key_collection);

		benchmark::DoNotOptimize(&result->v);
	}

	pvda_glwe_free(result);

	delete_automorphism_key_collection(auto_key_collection, 1);

	pvda_glwe_sk_free(sk);
	pvda_glwe_sk_prep_free(sk_prep);

	pvda_rnx_free(m_univ_rnx);
	pvda_glwe_free(glwe_ct);

	pvda_backend_free(module);
	delete_glwegadget_params(params_glwegadget);
}

BENCHMARK(test_hom_trace);

void test_expand_compressed_trace(benchmark::State& state)
{
	PvdaBackend* module                 = pvda_backend_new_spqlios(NBASE);
	PvdaGlweParams params_glwe_val      = bm_glwe_params(NBASE, KBASE, KAPPABASE, NLIMBSBASE);
	const PvdaGlweParams* params_glwe   = &params_glwe_val;
	PvdaNoise noise                     = {PVDA_NOISE_UNIFORM_POW2, SIGMABASE};
	GLWEGadgetParams* params_glwegadget = new_glwegadget_params(params_glwe, KAPPABASE, LBASE);
	GGSWParams* params_ggsw             = new_ggsw_params(params_glwe, KBASE, KAPPABASE, NLIMBSBASE);

	uint64_t k  = params_glwe->k;
	uint64_t nn = params_glwe->nn;

	PvdaGlweSk* sk          = pvda_glwe_sk_new(params_glwe);
	PvdaGlweSkPrep* sk_prep = pvda_glwe_sk_prep_new(module, params_glwe);

	PvdaZnx* m_univ   = pvda_znx_new(params_glwe->nn);
	PvdaBiv* biv_tmp  = pvda_biv_new(module, params_glwe->nb_limbs_mask, params_glwe->log2_base);
	PvdaGlwe* glwe_ct = pvda_glwe_new(module, params_glwe);

	pvda_glwe_sk_sample_uniform(pvdai_backend_get_rng(module), sk, 1);
	pvda_glwe_sk_prepare(module, sk_prep, sk);

	GLWEAutomorphismKeyCollection* automorphism_keys = new_automorphism_key_collection(2 * params_glwe->nn);

	for (uint64_t i = 1; (1ULL << i) <= params_glwe->nn; ++i)
	{
		int64_t p                             = (int64_t)params_glwe->nn / (1LL << (i - 1)) + 1;
		GLWEAutomorphismKey* automorphism_key = new_automorphism_key(module, params_glwegadget);
		glwe_automorphism_key_generate(module, automorphism_key, sk_prep, p, &noise);
		glwegadget_key_collection_put_key(automorphism_keys, automorphism_key, p);
	}

	GGSWCiphertextPrep** ggsw_ksks = (GGSWCiphertextPrep**)calloc(k, sizeof(GGSWCiphertextPrep*));
	GGSWCiphertext* ggsw_tmp       = new_ggsw(params_ggsw);
	PvdaZnx* neg_sk_i              = pvda_znx_new(params_glwe->nn);
	for (uint64_t i = 0; i < k; ++i)
	{
		ggsw_ksks[i] = new_ggsw_prep(module, params_ggsw);
		for (uint64_t p = 0; p < nn; ++p)
		{
			neg_sk_i->ptr[p] = -pvda_glwe_sk_prep_get_coef(sk_prep, i).ptr[p];
		}
		ggsw_secret_encrypt(module, ggsw_tmp, sk_prep, neg_sk_i, &noise);
		ggsw_prepare(module, ggsw_ksks[i], ggsw_tmp);
	}
	pvda_znx_free(neg_sk_i);
	delete_ggsw(ggsw_tmp);

	int bund = D;
	memset(m_univ->ptr, 0, m_univ->nn * sizeof(*m_univ->ptr));

	pvda_znx_sample_uniform_pow2(pvdai_backend_get_rng(module), m_univ, 1);

	glwegadget_packed_secret_encrypt(module, &glwe_ct->v, params_glwegadget, sk_prep, m_univ, bund, &noise);

	GGSWCiphertext** results = (GGSWCiphertext**)calloc(bund, sizeof(GGSWCiphertext*));
	for (int i = 0; i < bund; ++i)
	{
		results[i] = new_ggsw(params_ggsw);
	}

	for (auto _ : state)
	{
		packed_glwegadget_trace_expand_ggsw(module, results, bund, params_glwegadget->l_tilde, &glwe_ct->v,
		                                    automorphism_keys, (const GGSWCiphertextPrep**)ggsw_ksks);
		benchmark::DoNotOptimize(results);
	}
	for (int i = 0; i < bund; ++i)
	{
		delete_ggsw(results[i]);
	}
	delete_automorphism_key_collection(automorphism_keys, 1);

	pvda_glwe_sk_free(sk);
	pvda_glwe_sk_prep_free(sk_prep);

	pvda_biv_free(biv_tmp);
	pvda_glwe_free(glwe_ct);
	pvda_backend_free(module);
	delete_glwegadget_params(params_glwegadget);
	delete_ggsw_params(params_ggsw);
	pvda_znx_free(m_univ);
}
BENCHMARK(test_expand_compressed_trace);

void test_expand_compressed_trace_gad(benchmark::State& state)
{
	PvdaBackend* module                 = pvda_backend_new_spqlios(NBASE);
	PvdaGlweParams params_glwe_val      = bm_glwe_params(NBASE, KBASE, KAPPABASE, NLIMBSBASE);
	const PvdaGlweParams* params_glwe   = &params_glwe_val;
	PvdaNoise noise                     = {PVDA_NOISE_UNIFORM_POW2, SIGMABASE};
	GLWEGadgetParams* params_glwegadget = new_glwegadget_params(params_glwe, KAPPABASE, LBASE);
	GGSWParams* params_ggsw             = new_ggsw_params(params_glwe, KBASE, KAPPABASE, NLIMBSBASE);

	uint64_t k  = params_glwe->k;
	uint64_t nn = params_glwe->nn;

	PvdaGlweSk* sk          = pvda_glwe_sk_new(params_glwe);
	PvdaGlweSkPrep* sk_prep = pvda_glwe_sk_prep_new(module, params_glwe);

	PvdaZnx* m_univ   = pvda_znx_new(params_glwe->nn);
	PvdaBiv* biv_tmp  = pvda_biv_new(module, params_glwe->nb_limbs_mask, params_glwe->log2_base);
	PvdaGlwe* glwe_ct = pvda_glwe_new(module, params_glwe);

	pvda_glwe_sk_sample_uniform(pvdai_backend_get_rng(module), sk, 1);
	pvda_glwe_sk_prepare(module, sk_prep, sk);

	GLWEAutomorphismKeyCollection* auto_key_collection = new_automorphism_key_collection(2 * params_glwe->nn);

	for (uint64_t i = 1; (1ULL << i) <= params_glwe->nn; ++i)
	{
		int64_t p                             = (int64_t)params_glwe->nn / (1LL << (i - 1)) + 1;
		GLWEAutomorphismKey* automorphism_key = new_automorphism_key(module, params_glwegadget);
		glwe_automorphism_key_generate(module, automorphism_key, sk_prep, p, &noise);
		glwegadget_key_collection_put_key(auto_key_collection, automorphism_key, p);
	}

	GGSWCiphertext** ggsw_ksks = (GGSWCiphertext**)calloc(k, sizeof(GGSWCiphertext*));
	PvdaZnx* neg_sk_i          = pvda_znx_new(params_glwe->nn);
	for (uint64_t i = 0; i < k; ++i)
	{
		ggsw_ksks[i] = new_ggsw(params_ggsw);
		for (uint64_t p = 0; p < nn; ++p)
		{
			neg_sk_i->ptr[p] = -pvda_glwe_sk_prep_get_coef(sk_prep, i).ptr[p];
		}
		ggsw_secret_encrypt(module, ggsw_ksks[i], sk_prep, neg_sk_i, &noise);
	}
	pvda_znx_free(neg_sk_i);

	int bund = D;

	memset(m_univ->ptr, 0, m_univ->nn * sizeof(*m_univ->ptr));

	// Get the message in univariate RnX form for expected result
	pvda_znx_sample_uniform_pow2(pvdai_backend_get_rng(module), m_univ, 1);

	glwegadget_packed_secret_encrypt(module, &glwe_ct->v, params_glwegadget, sk_prep, m_univ, bund, &noise);

	GLWEGadgetCiphertext** results = (GLWEGadgetCiphertext**)calloc(bund, sizeof(GLWEGadgetCiphertext*));
	for (int i = 0; i < bund; ++i)
	{
		results[i] = new_glwegadget(params_glwegadget);
	}

	for (auto _ : state)
	{
		packed_glwegadget_trace_expand(module, results, bund, params_glwegadget->l_tilde, &glwe_ct->v,
		                               auto_key_collection);

		benchmark::DoNotOptimize(results);
	}
	for (int i = 0; i < bund; ++i)
	{
		delete_glwegadget(results[i]);
	}
	delete_automorphism_key_collection(auto_key_collection, 1);

	pvda_glwe_sk_free(sk);
	pvda_glwe_sk_prep_free(sk_prep);

	pvda_biv_free(biv_tmp);
	pvda_glwe_free(glwe_ct);
	pvda_backend_free(module);
	delete_glwegadget_params(params_glwegadget);
	delete_ggsw_params(params_ggsw);
	pvda_znx_free(m_univ);
}
BENCHMARK(test_expand_compressed_trace_gad);
