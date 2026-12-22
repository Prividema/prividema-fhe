
#include <benchmark/benchmark.h>

#include <cmath>
#include <cstdlib>
#include <cstring>

#include "adapter/backend_internal.h"
#include "utils.hpp"

extern "C" {
#include "common/error_internal.h"
#include "pvda/adapter/backend.h"
#include "pvda/ggsw/expand.h"
#include "pvda/ggsw/gadget.h"
#include "pvda/ggsw/ggsw.h"
#include "pvda/ggsw/key.h"
#include "pvda/ggsw/params.h"
#include "pvda/glwe/dft.h"
#include "pvda/glwe/params.h"
#include "pvda/glwe/sk.h"
#include "pvda/poly/biv.h"
#include "pvda/poly/sample.h"
#include "pvda/poly/univ.h"
}

#include "params.h"

#define D 16  //Number of non-zero coefficients in the GLWE to expand

/** @brief The automorphism keys of X -> X^(N/2^t + 1) for 2^t < N. */
static PvdaAutokeySet* bm_autokey_set(const PvdaBackend* module, const PvdaGadgetParams* params,
                                      const PvdaGlweSkPrep* sk, const PvdaNoise* noise)
{
	uint64_t nn         = params->row.nn;
	PvdaAutokeySet* set = pvda_autokey_set_new(2 * nn);
	if (!set) abort();
	for (uint64_t i = 1; (1ULL << i) <= nn; ++i)
	{
		int64_t p        = (int64_t)nn / (1LL << (i - 1)) + 1;
		PvdaAutokey* key = pvda_autokey_new(module, params);
		if (!key || pvda_autokey_keygen(module, pvdai_backend_get_rng(module), key, sk, p, noise) != 0 ||
		    pvda_autokey_set_add(set, key) != 0)
			abort();
	}
	return set;
}

void test_expand_trace(benchmark::State& state)
{
	PvdaBackend* module                = pvda_backend_new_spqlios(NBASE);
	PvdaGlweParams params_glwe_val     = bm_glwe_params(NBASE, KBASE, KAPPABASE, NLIMBSBASE);
	const PvdaGlweParams* params_glwe  = &params_glwe_val;
	PvdaNoise noise                    = {PVDA_NOISE_UNIFORM_POW2, SIGMABASE};
	PvdaGadgetParams params_glwegadget = bm_gadget_params(params_glwe, KAPPABASE, LBASE);
	noise.sigma                        = 0;

	PvdaGlweSk* sk          = pvda_glwe_sk_new(params_glwe);
	PvdaGlweSkPrep* sk_prep = pvda_glwe_sk_prep_new(module, params_glwe);

	PvdaRnx* m_univ_rnx = pvda_rnx_new(params_glwe->nn);
	PvdaGlwe* glwe_ct   = pvda_glwe_new(module, params_glwe);

	pvda_glwe_sk_sample_uniform(pvdai_backend_get_rng(module), sk, 1);
	pvda_glwe_sk_prepare(module, sk_prep, sk);

	PvdaAutokeySet* auto_key_collection = bm_autokey_set(module, &params_glwegadget, sk_prep, &noise);
	int bund                            = D;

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
		pvda_glwe_expand(module, views, bund, &glwe_ct->v, auto_key_collection);

		benchmark::DoNotOptimize(views);
	}

	for (int i = 0; i < bund; ++i)
	{
		pvda_glwe_free(results[i]);
	}
	free(views);
	free(results);

	pvda_autokey_set_free(auto_key_collection);

	pvda_glwe_sk_free(sk);
	pvda_glwe_sk_prep_free(sk_prep);

	pvda_rnx_free(m_univ_rnx);
	pvda_glwe_free(glwe_ct);

	pvda_backend_free(module);
}

BENCHMARK(test_expand_trace);

void test_hom_trace(benchmark::State& state)
{
	PvdaBackend* module                = pvda_backend_new_spqlios(NBASE);
	PvdaGlweParams params_glwe_val     = bm_glwe_params(NBASE, KBASE, KAPPABASE, NLIMBSBASE);
	const PvdaGlweParams* params_glwe  = &params_glwe_val;
	PvdaNoise noise                    = {PVDA_NOISE_UNIFORM_POW2, SIGMABASE};
	PvdaGadgetParams params_glwegadget = bm_gadget_params(params_glwe, KAPPABASE, LBASE);
	noise.sigma                        = 0;

	PvdaGlweSk* sk          = pvda_glwe_sk_new(params_glwe);
	PvdaGlweSkPrep* sk_prep = pvda_glwe_sk_prep_new(module, params_glwe);

	PvdaRnx* m_univ_rnx = pvda_rnx_new(params_glwe->nn);
	PvdaGlwe* glwe_ct   = pvda_glwe_new(module, params_glwe);

	pvda_glwe_sk_sample_uniform(pvdai_backend_get_rng(module), sk, 1);
	pvda_glwe_sk_prepare(module, sk_prep, sk);

	PvdaAutokeySet* auto_key_collection = bm_autokey_set(module, &params_glwegadget, sk_prep, &noise);
	int bund                            = D;

	memset(m_univ_rnx->ptr, 0, m_univ_rnx->nn * sizeof(*m_univ_rnx->ptr));

	rnx_random_vec(module, m_univ_rnx, params_glwe);

	bm_glwe_encrypt_rnx(module, &glwe_ct->v, sk_prep, m_univ_rnx, &noise);

	PvdaGlwe* result;
	result = pvda_glwe_new(module, params_glwe);

	for (auto _ : state)
	{
		pvda_glwe_trace(module, &result->v, &glwe_ct->v, bund, D / 2, auto_key_collection);

		benchmark::DoNotOptimize(&result->v);
	}

	pvda_glwe_free(result);

	pvda_autokey_set_free(auto_key_collection);

	pvda_glwe_sk_free(sk);
	pvda_glwe_sk_prep_free(sk_prep);

	pvda_rnx_free(m_univ_rnx);
	pvda_glwe_free(glwe_ct);

	pvda_backend_free(module);
}

BENCHMARK(test_hom_trace);

void test_expand_compressed_trace(benchmark::State& state)
{
	PvdaBackend* module                = pvda_backend_new_spqlios(NBASE);
	PvdaGlweParams params_glwe_val     = bm_glwe_params(NBASE, KBASE, KAPPABASE, NLIMBSBASE);
	const PvdaGlweParams* params_glwe  = &params_glwe_val;
	PvdaNoise noise                    = {PVDA_NOISE_UNIFORM_POW2, SIGMABASE};
	PvdaGadgetParams params_glwegadget = bm_gadget_params(params_glwe, KAPPABASE, LBASE);
	PvdaGlweParams params_in           = bm_glwe_params(NBASE, KBASE, KAPPABASE, NLIMBSBASE);
	PvdaGgswParams params_ggsw         = bm_ggsw_params(&params_in, params_glwe);

	PvdaGlweSk* sk          = pvda_glwe_sk_new(params_glwe);
	PvdaGlweSkPrep* sk_prep = pvda_glwe_sk_prep_new(module, params_glwe);

	PvdaZnx* m_univ   = pvda_znx_new(params_glwe->nn);
	PvdaBiv* biv_tmp  = pvda_biv_new(module, params_glwe->nb_limbs_mask, params_glwe->log2_base);
	PvdaGlwe* glwe_ct = pvda_glwe_new(module, params_glwe);

	pvda_glwe_sk_sample_uniform(pvdai_backend_get_rng(module), sk, 1);
	pvda_glwe_sk_prepare(module, sk_prep, sk);

	PvdaAutokeySet* automorphism_keys = bm_autokey_set(module, &params_glwegadget, sk_prep, &noise);

	PvdaGgswKsk* ggsw_ksk = pvda_ggsw_ksk_new(module, &params_ggsw);
	pvda_ggsw_ksk_keygen(module, pvdai_backend_get_rng(module), ggsw_ksk, sk_prep, &noise);

	int bund = D;
	memset(m_univ->ptr, 0, m_univ->nn * sizeof(*m_univ->ptr));

	pvda_znx_sample_uniform_pow2(pvdai_backend_get_rng(module), m_univ, 1);

	pvda_gadget_encrypt_packed(module, pvdai_backend_get_rng(module), &glwe_ct->v, &params_glwegadget, sk_prep, m_univ,
	                           bund, &noise);

	PvdaGgsw** results = (PvdaGgsw**)calloc(bund, sizeof(PvdaGgsw*));
	for (int i = 0; i < bund; ++i)
	{
		results[i] = pvda_ggsw_new(module, &params_ggsw);
	}

	for (auto _ : state)
	{
		pvda_ggsw_expand(module, results, bund, &glwe_ct->v, automorphism_keys, ggsw_ksk);
		benchmark::DoNotOptimize(results);
	}
	for (int i = 0; i < bund; ++i)
	{
		pvda_ggsw_free(results[i]);
	}
	pvda_autokey_set_free(automorphism_keys);
	pvda_ggsw_ksk_free(ggsw_ksk);

	pvda_glwe_sk_free(sk);
	pvda_glwe_sk_prep_free(sk_prep);

	pvda_biv_free(biv_tmp);
	pvda_glwe_free(glwe_ct);
	pvda_backend_free(module);
	pvda_znx_free(m_univ);
}
BENCHMARK(test_expand_compressed_trace);

void test_expand_compressed_trace_gad(benchmark::State& state)
{
	PvdaBackend* module                = pvda_backend_new_spqlios(NBASE);
	PvdaGlweParams params_glwe_val     = bm_glwe_params(NBASE, KBASE, KAPPABASE, NLIMBSBASE);
	const PvdaGlweParams* params_glwe  = &params_glwe_val;
	PvdaNoise noise                    = {PVDA_NOISE_UNIFORM_POW2, SIGMABASE};
	PvdaGadgetParams params_glwegadget = bm_gadget_params(params_glwe, KAPPABASE, LBASE);

	PvdaGlweSk* sk          = pvda_glwe_sk_new(params_glwe);
	PvdaGlweSkPrep* sk_prep = pvda_glwe_sk_prep_new(module, params_glwe);

	PvdaZnx* m_univ   = pvda_znx_new(params_glwe->nn);
	PvdaBiv* biv_tmp  = pvda_biv_new(module, params_glwe->nb_limbs_mask, params_glwe->log2_base);
	PvdaGlwe* glwe_ct = pvda_glwe_new(module, params_glwe);

	pvda_glwe_sk_sample_uniform(pvdai_backend_get_rng(module), sk, 1);
	pvda_glwe_sk_prepare(module, sk_prep, sk);

	PvdaAutokeySet* auto_key_collection = bm_autokey_set(module, &params_glwegadget, sk_prep, &noise);

	int bund = D;

	memset(m_univ->ptr, 0, m_univ->nn * sizeof(*m_univ->ptr));

	// Get the message in univariate RnX form for expected result
	pvda_znx_sample_uniform_pow2(pvdai_backend_get_rng(module), m_univ, 1);

	pvda_gadget_encrypt_packed(module, pvdai_backend_get_rng(module), &glwe_ct->v, &params_glwegadget, sk_prep, m_univ,
	                           bund, &noise);

	PvdaGadget** results = (PvdaGadget**)calloc(bund, sizeof(PvdaGadget*));
	for (int i = 0; i < bund; ++i)
	{
		results[i] = pvda_gadget_new(module, &params_glwegadget);
	}

	for (auto _ : state)
	{
		pvda_gadget_expand(module, results, bund, &glwe_ct->v, auto_key_collection);

		benchmark::DoNotOptimize(results);
	}
	for (int i = 0; i < bund; ++i)
	{
		pvda_gadget_free(results[i]);
	}
	pvda_autokey_set_free(auto_key_collection);

	pvda_glwe_sk_free(sk);
	pvda_glwe_sk_prep_free(sk_prep);

	pvda_biv_free(biv_tmp);
	pvda_glwe_free(glwe_ct);
	pvda_backend_free(module);
	pvda_znx_free(m_univ);
}
BENCHMARK(test_expand_compressed_trace_gad);
