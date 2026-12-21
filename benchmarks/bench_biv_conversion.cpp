#include <benchmark/benchmark.h>

extern "C" {
#include "adapter/backend_internal.h"
#include "pvda/glwe/params.h"
#include "pvda/poly/biv.h"
#include "pvda/poly/sample.h"
#include "pvda/poly/univ.h"
}
#include "params.h"
#include "utils.hpp"

void bench_univ_biv_rnx(benchmark::State& state)
{
	PvdaBackend* module               = pvda_backend_new_spqlios(NBASE);
	PvdaGlweParams params_glwe_val    = bm_glwe_params(NBASE, KBASE, KAPPABASE, NLIMBSBASE);
	const PvdaGlweParams* params_glwe = &params_glwe_val;
	PvdaNoise noise                   = {PVDA_NOISE_UNIFORM_POW2, SIGMABASE};

	PvdaRnx* m     = pvda_rnx_new(params_glwe->nn);
	PvdaBiv* m_biv = pvda_biv_new(module, params_glwe->nb_limbs_mask, params_glwe->log2_base);
	rnx_random_vec(module, m, params_glwe);

	for (auto _ : state)
	{
		pvda_rnx_to_biv(module, &m_biv->v, m, 0);
		benchmark::DoNotOptimize(&m_biv->v);
	}

	pvda_rnx_free(m);
	pvda_biv_free(m_biv);

	pvda_backend_free(module);
}

BENCHMARK(bench_univ_biv_rnx);

void bench_biv_normalize(benchmark::State& state)
{
	PvdaBackend* module               = pvda_backend_new_spqlios(NBASE);
	PvdaGlweParams params_glwe_val    = bm_glwe_params(NBASE, KBASE, KAPPABASE, NLIMBSBASE);
	const PvdaGlweParams* params_glwe = &params_glwe_val;
	PvdaNoise noise                   = {PVDA_NOISE_UNIFORM_POW2, SIGMABASE};

	PvdaRnx* m     = pvda_rnx_new(params_glwe->nn);
	PvdaBiv* m_biv = pvda_biv_new(module, params_glwe->nb_limbs_mask, params_glwe->log2_base);

	rnx_random_vec(module, m, params_glwe);

	pvda_rnx_to_biv(module, &m_biv->v, m, 0);

	for (auto _ : state)
	{
		pvda_biv_normalize(module, &m_biv->v, &m_biv->v);
		benchmark::DoNotOptimize(&m_biv->v);
	}

	pvda_rnx_free(m);
	pvda_biv_free(m_biv);

	pvda_backend_free(module);
}

BENCHMARK(bench_biv_normalize);

void bench_univ_biv_rnx_via_tnx(benchmark::State& state)
{
	PvdaBackend* module               = pvda_backend_new_spqlios(NBASE);
	PvdaGlweParams params_glwe_val    = bm_glwe_params(NBASE, KBASE, KAPPABASE, NLIMBSBASE);
	const PvdaGlweParams* params_glwe = &params_glwe_val;
	PvdaNoise noise                   = {PVDA_NOISE_UNIFORM_POW2, SIGMABASE};

	PvdaRnx* m     = pvda_rnx_new(params_glwe->nn);
	PvdaBiv* m_biv = pvda_biv_new(module, params_glwe->nb_limbs_mask, params_glwe->log2_base);
	PvdaTnx* m_tnx = pvda_tnx_new(params_glwe->nn);
	rnx_random_vec(module, m, params_glwe);

	for (auto _ : state)
	{
		pvda_rnx_to_tnx(m_tnx, m);
		pvda_tnx_to_biv(module, &m_biv->v, m_tnx, 0);
		benchmark::DoNotOptimize(&m_biv->v);
	}

	pvda_rnx_free(m);
	pvda_tnx_free(m_tnx);
	pvda_biv_free(m_biv);

	pvda_backend_free(module);
}

BENCHMARK(bench_univ_biv_rnx_via_tnx);

void bench_univ_biv_tnx(benchmark::State& state)
{
	PvdaBackend* module               = pvda_backend_new_spqlios(NBASE);
	PvdaGlweParams params_glwe_val    = bm_glwe_params(NBASE, KBASE, KAPPABASE, NLIMBSBASE);
	const PvdaGlweParams* params_glwe = &params_glwe_val;
	PvdaNoise noise                   = {PVDA_NOISE_UNIFORM_POW2, SIGMABASE};

	PvdaTnx* m     = pvda_tnx_new(params_glwe->nn);
	PvdaBiv* m_biv = pvda_biv_new(module, params_glwe->nb_limbs_mask, params_glwe->log2_base);
	pvda_tnx_sample_uniform(pvdai_backend_get_rng(module), m);

	for (auto _ : state)
	{
		pvda_tnx_to_biv(module, &m_biv->v, m, 0);
		benchmark::DoNotOptimize(&m_biv->v);
	}

	pvda_tnx_free(m);
	pvda_biv_free(m_biv);

	pvda_backend_free(module);
}

BENCHMARK(bench_univ_biv_tnx);

void bench_biv_univ_tnx(benchmark::State& state)
{
	PvdaBackend* module               = pvda_backend_new_spqlios(NBASE);
	PvdaGlweParams params_glwe_val    = bm_glwe_params(NBASE, KBASE, KAPPABASE, NLIMBSBASE);
	const PvdaGlweParams* params_glwe = &params_glwe_val;
	PvdaNoise noise                   = {PVDA_NOISE_UNIFORM_POW2, SIGMABASE};

	PvdaTnx* m      = pvda_tnx_new(params_glwe->nn);
	PvdaTnx* m_back = pvda_tnx_new(params_glwe->nn);
	PvdaBiv* m_biv  = pvda_biv_new(module, params_glwe->nb_limbs_mask, params_glwe->log2_base);
	pvda_tnx_sample_uniform(pvdai_backend_get_rng(module), m);
	pvda_tnx_to_biv(module, &m_biv->v, m, 0);

	for (auto _ : state)
	{
		pvda_biv_to_tnx(module, m_back, &m_biv->v, 0);
		benchmark::DoNotOptimize(m_back);
	}

	pvda_tnx_free(m_back);
	pvda_tnx_free(m);
	pvda_biv_free(m_biv);

	pvda_backend_free(module);
}

BENCHMARK(bench_biv_univ_tnx);

void bench_biv_univ_rnx(benchmark::State& state)
{
	PvdaBackend* module               = pvda_backend_new_spqlios(NBASE);
	PvdaGlweParams params_glwe_val    = bm_glwe_params(NBASE, KBASE, KAPPABASE, NLIMBSBASE);
	const PvdaGlweParams* params_glwe = &params_glwe_val;
	PvdaNoise noise                   = {PVDA_NOISE_UNIFORM_POW2, SIGMABASE};

	PvdaRnx* m      = pvda_rnx_new(params_glwe->nn);
	PvdaRnx* m_back = pvda_rnx_new(params_glwe->nn);
	PvdaBiv* m_biv  = pvda_biv_new(module, params_glwe->nb_limbs_mask, params_glwe->log2_base);
	rnx_random_vec(module, m, params_glwe);
	pvda_rnx_to_biv(module, &m_biv->v, m, 0);

	for (auto _ : state)
	{
		pvda_biv_to_rnx(module, m_back, &m_biv->v, 0);
		benchmark::DoNotOptimize(m_back);
	}

	pvda_rnx_free(m);
	pvda_rnx_free(m_back);
	pvda_biv_free(m_biv);

	pvda_backend_free(module);
}

BENCHMARK(bench_biv_univ_rnx);
