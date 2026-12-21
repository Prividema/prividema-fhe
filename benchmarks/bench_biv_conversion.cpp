#include <benchmark/benchmark.h>

extern "C" {
#include "adapter/backend_internal.h"
#include "glwe_params.h"
#include "pvda/poly/biv.h"
#include "pvda/poly/sample.h"
#include "pvda/poly/univ.h"
}
#include "params.h"
#include "utils.hpp"

void bench_univ_biv_rnx(benchmark::State& state)
{
	PvdaBackend* module = pvda_backend_new_spqlios(NBASE);
	GLWEParams* params_glwe =
	    new_glwe_params(NBASE, KBASE, KAPPABASE, NLIMBSBASE, SIGMABASE, NOISE_UNIFORM_POWER_OF_TWO);

	PvdaRnx* m     = pvda_rnx_new(params_glwe->nn);
	PvdaBiv* m_biv = pvda_biv_new(module, glwe_params_l_a(params_glwe), params_glwe->kappa);
	rnx_random_vec(module, m, params_glwe);

	for (auto _ : state)
	{
		pvda_rnx_to_biv(module, &m_biv->v, m, 0);
		benchmark::DoNotOptimize(&m_biv->v);
	}

	pvda_rnx_free(m);
	pvda_biv_free(m_biv);

	delete_glwe_params(params_glwe);
	pvda_backend_free(module);
}

BENCHMARK(bench_univ_biv_rnx);

void bench_biv_normalize(benchmark::State& state)
{
	PvdaBackend* module = pvda_backend_new_spqlios(NBASE);
	GLWEParams* params_glwe =
	    new_glwe_params(NBASE, KBASE, KAPPABASE, NLIMBSBASE, SIGMABASE, NOISE_UNIFORM_POWER_OF_TWO);

	PvdaRnx* m     = pvda_rnx_new(params_glwe->nn);
	PvdaBiv* m_biv = pvda_biv_new(module, glwe_params_l_a(params_glwe), params_glwe->kappa);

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
	delete_glwe_params(params_glwe);
}

BENCHMARK(bench_biv_normalize);

void bench_univ_biv_rnx_via_tnx(benchmark::State& state)
{
	PvdaBackend* module = pvda_backend_new_spqlios(NBASE);
	GLWEParams* params_glwe =
	    new_glwe_params(NBASE, KBASE, KAPPABASE, NLIMBSBASE, SIGMABASE, NOISE_UNIFORM_POWER_OF_TWO);

	PvdaRnx* m     = pvda_rnx_new(params_glwe->nn);
	PvdaBiv* m_biv = pvda_biv_new(module, glwe_params_l_a(params_glwe), params_glwe->kappa);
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

	delete_glwe_params(params_glwe);
	pvda_backend_free(module);
}

BENCHMARK(bench_univ_biv_rnx_via_tnx);

void bench_univ_biv_tnx(benchmark::State& state)
{
	PvdaBackend* module = pvda_backend_new_spqlios(NBASE);
	GLWEParams* params_glwe =
	    new_glwe_params(NBASE, KBASE, KAPPABASE, NLIMBSBASE, SIGMABASE, NOISE_UNIFORM_POWER_OF_TWO);

	PvdaTnx* m     = pvda_tnx_new(params_glwe->nn);
	PvdaBiv* m_biv = pvda_biv_new(module, glwe_params_l_a(params_glwe), params_glwe->kappa);
	pvda_tnx_sample_uniform(pvdai_backend_get_rng(module), m);

	for (auto _ : state)
	{
		pvda_tnx_to_biv(module, &m_biv->v, m, 0);
		benchmark::DoNotOptimize(&m_biv->v);
	}

	pvda_tnx_free(m);
	pvda_biv_free(m_biv);

	delete_glwe_params(params_glwe);
	pvda_backend_free(module);
}

BENCHMARK(bench_univ_biv_tnx);

void bench_biv_univ_tnx(benchmark::State& state)
{
	PvdaBackend* module = pvda_backend_new_spqlios(NBASE);
	GLWEParams* params_glwe =
	    new_glwe_params(NBASE, KBASE, KAPPABASE, NLIMBSBASE, SIGMABASE, NOISE_UNIFORM_POWER_OF_TWO);

	PvdaTnx* m      = pvda_tnx_new(params_glwe->nn);
	PvdaTnx* m_back = pvda_tnx_new(params_glwe->nn);
	PvdaBiv* m_biv  = pvda_biv_new(module, glwe_params_l_a(params_glwe), params_glwe->kappa);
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

	delete_glwe_params(params_glwe);
	pvda_backend_free(module);
}

BENCHMARK(bench_biv_univ_tnx);

void bench_biv_univ_rnx(benchmark::State& state)
{
	PvdaBackend* module = pvda_backend_new_spqlios(NBASE);
	GLWEParams* params_glwe =
	    new_glwe_params(NBASE, KBASE, KAPPABASE, NLIMBSBASE, SIGMABASE, NOISE_UNIFORM_POWER_OF_TWO);

	PvdaRnx* m      = pvda_rnx_new(params_glwe->nn);
	PvdaRnx* m_back = pvda_rnx_new(params_glwe->nn);
	PvdaBiv* m_biv  = pvda_biv_new(module, glwe_params_l_a(params_glwe), params_glwe->kappa);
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

	delete_glwe_params(params_glwe);
	pvda_backend_free(module);
}

BENCHMARK(bench_biv_univ_rnx);
