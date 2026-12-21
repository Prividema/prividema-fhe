#include <benchmark/benchmark.h>

extern "C" {
#include "adapter/backend_internal.h"
#include "pvda/glwe/dft.h"
#include "pvda/glwe/params.h"
#include "pvda/glwe/sk.h"
#include "pvda/poly/biv.h"
#include "pvda/poly/sample.h"
#include "pvda/poly/univ.h"
}

#include "params.h"
#include "utils.hpp"

void bench_encrypt_rnx(benchmark::State& state)
{
	PvdaBackend* module               = pvda_backend_new_spqlios(NBASE);
	PvdaGlweParams params_glwe_val    = bm_glwe_params(NBASE, KBASE, KAPPABASE, NLIMBSBASE);
	const PvdaGlweParams* params_glwe = &params_glwe_val;
	PvdaNoise noise                   = {PVDA_NOISE_UNIFORM_POW2, SIGMABASE};

	PvdaGlweSk* sk          = pvda_glwe_sk_new(params_glwe);
	PvdaGlweSkPrep* sk_prep = pvda_glwe_sk_prep_new(module, params_glwe);
	PvdaRnx* m              = pvda_rnx_new(params_glwe->nn);
	PvdaGlwe* glwe_computed = pvda_glwe_new(module, params_glwe);

	pvda_glwe_sk_sample_uniform(pvdai_backend_get_rng(module), sk, SKBITS);
	pvda_glwe_sk_prepare(module, sk_prep, sk);

	rnx_random_vec(module, m, params_glwe);

	for (auto _ : state)
	{
		bm_glwe_encrypt_rnx(module, &glwe_computed->v, sk_prep, m, &noise);
		benchmark::DoNotOptimize(&glwe_computed->v);
	}

	pvda_rnx_free(m);
	pvda_glwe_free(glwe_computed);
	pvda_glwe_sk_free(sk);
	pvda_glwe_sk_prep_free(sk_prep);
	pvda_backend_free(module);
}

BENCHMARK(bench_encrypt_rnx);

void bench_encrypt_tnx(benchmark::State& state)
{
	PvdaBackend* module               = pvda_backend_new_spqlios(NBASE);
	PvdaGlweParams params_glwe_val    = bm_glwe_params(NBASE, KBASE, KAPPABASE, NLIMBSBASE);
	const PvdaGlweParams* params_glwe = &params_glwe_val;
	PvdaNoise noise                   = {PVDA_NOISE_UNIFORM_POW2, SIGMABASE};

	PvdaGlweSk* sk          = pvda_glwe_sk_new(params_glwe);
	PvdaGlweSkPrep* sk_prep = pvda_glwe_sk_prep_new(module, params_glwe);
	PvdaTnx* m              = pvda_tnx_new(params_glwe->nn);
	PvdaGlwe* glwe_computed = pvda_glwe_new(module, params_glwe);

	pvda_glwe_sk_sample_uniform(pvdai_backend_get_rng(module), sk, SKBITS);
	pvda_glwe_sk_prepare(module, sk_prep, sk);

	pvda_tnx_sample_uniform(pvdai_backend_get_rng(module), m);

	for (auto _ : state)
	{
		bm_glwe_encrypt_tnx(module, &glwe_computed->v, sk_prep, m, &noise);
		benchmark::DoNotOptimize(&glwe_computed->v);
	}

	pvda_tnx_free(m);
	pvda_glwe_free(glwe_computed);
	pvda_glwe_sk_free(sk);
	pvda_glwe_sk_prep_free(sk_prep);
	pvda_backend_free(module);
}

BENCHMARK(bench_encrypt_tnx);

void bench_encrypt_tnx_normalnoise(benchmark::State& state)
{
	PvdaBackend* module               = pvda_backend_new_spqlios(NBASE);
	PvdaGlweParams params_glwe_val    = bm_glwe_params(NBASE, KBASE, KAPPABASE, NLIMBSBASE);
	const PvdaGlweParams* params_glwe = &params_glwe_val;
	PvdaNoise noise                   = {PVDA_NOISE_NORMAL, SIGMABASE};

	PvdaGlweSk* sk          = pvda_glwe_sk_new(params_glwe);
	PvdaGlweSkPrep* sk_prep = pvda_glwe_sk_prep_new(module, params_glwe);
	PvdaTnx* m              = pvda_tnx_new(params_glwe->nn);
	PvdaGlwe* glwe_computed = pvda_glwe_new(module, params_glwe);

	pvda_glwe_sk_sample_uniform(pvdai_backend_get_rng(module), sk, SKBITS);
	pvda_glwe_sk_prepare(module, sk_prep, sk);

	pvda_tnx_sample_uniform(pvdai_backend_get_rng(module), m);

	for (auto _ : state)
	{
		bm_glwe_encrypt_tnx(module, &glwe_computed->v, sk_prep, m, &noise);
		benchmark::DoNotOptimize(&glwe_computed->v);
	}

	pvda_tnx_free(m);
	pvda_glwe_free(glwe_computed);
	pvda_glwe_sk_free(sk);
	pvda_glwe_sk_prep_free(sk_prep);
	pvda_backend_free(module);
}

// Benchmark omitted until normal noise implementation
//BENCHMARK(bench_encrypt_tnx_normalnoise);
