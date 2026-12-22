#include <benchmark/benchmark.h>

extern "C" {
#include "adapter/backend_internal.h"
#include "pvda/ggsw/ggsw.h"
#include "pvda/ggsw/params.h"
#include "pvda/glwe/params.h"
#include "pvda/poly/biv.h"
#include "pvda/poly/sample.h"
#include "pvda/poly/univ.h"
}

#include "params.h"
#include "utils.hpp"
#define MSGBITS 12  //Bit size of m

void bench_unprepared_ggsw_ext_prod(benchmark::State& state)
{
	PvdaBackend* module               = pvda_backend_new_spqlios(NBASE);
	PvdaGlweParams params_glwe_val    = bm_glwe_params(NBASE, KBASE, KAPPABASE, NLIMBSBASE);
	const PvdaGlweParams* params_glwe = &params_glwe_val;
	PvdaNoise noise                   = {PVDA_NOISE_UNIFORM_POW2, SIGMABASE};
	PvdaGlweParams params_in          = bm_glwe_params(NBASE, KBASE, KAPPABASE, NLIMBSBASE);
	PvdaGgswParams params_ggsw        = bm_ggsw_params(&params_in, params_glwe);

	PvdaGlweSk* sk          = pvda_glwe_sk_new(params_glwe);
	PvdaGlweSkPrep* sk_prep = pvda_glwe_sk_prep_new(module, params_glwe);
	PvdaZnx* m              = pvda_znx_new(params_glwe->nn);
	PvdaGlwe* glwe_input    = pvda_glwe_new(module, params_glwe);
	PvdaGlwe* glwe_computed = pvda_glwe_new(module, params_glwe);
	PvdaGgsw* ggsw          = pvda_ggsw_new(module, &params_ggsw);
	PvdaGgswPrep* ggsw_prep = pvda_ggsw_prep_new(module, &params_ggsw);
	PvdaBiv* result_biv     = pvda_biv_new(module, params_glwe->nb_limbs_mask, params_glwe->log2_base);
	PvdaRnx* result_univ    = pvda_rnx_new(params_glwe->nn);
	PvdaRnx* m_glwe         = pvda_rnx_new(params_glwe->nn);

	pvda_glwe_sk_sample_uniform(pvdai_backend_get_rng(module), sk, SKBITS);
	pvda_glwe_sk_prepare(module, sk_prep, sk);

	pvda_znx_sample_uniform_pow2(pvdai_backend_get_rng(module), m, MSGBITS);
	rnx_random_vec(module, m_glwe, params_glwe);
	pvda_ggsw_encrypt(module, pvdai_backend_get_rng(module), ggsw, sk_prep, m, &noise);
	bm_glwe_encrypt_rnx(module, &glwe_input->v, sk_prep, m_glwe, &noise);

	for (auto _ : state)
	{
		pvda_ggsw_prepare(module, ggsw_prep, ggsw);
		pvda_glwe_external_product(module, &glwe_computed->v, &glwe_input->v, ggsw_prep);
		benchmark::DoNotOptimize(&glwe_computed->v);
	}

	pvda_glwe_sk_free(sk);
	pvda_glwe_sk_prep_free(sk_prep);
	pvda_znx_free(m);
	pvda_glwe_free(glwe_input);
	pvda_glwe_free(glwe_computed);
	pvda_ggsw_free(ggsw);
	pvda_ggsw_prep_free(ggsw_prep);
	pvda_biv_free(result_biv);
	pvda_rnx_free(result_univ);
	pvda_rnx_free(m_glwe);

	pvda_backend_free(module);
}

BENCHMARK(bench_unprepared_ggsw_ext_prod);

void bench_ggsw_prepared_prod(benchmark::State& state)
{
	double sigma = ldexp(1.0, 4 - (LBASE)*KAPPABASE);

	PvdaBackend* module               = pvda_backend_new_spqlios(NBASE);
	PvdaGlweParams params_glwe_val    = bm_glwe_params(NBASE, KBASE, KAPPABASE, NLIMBSBASE);
	const PvdaGlweParams* params_glwe = &params_glwe_val;
	PvdaNoise noise                   = {PVDA_NOISE_UNIFORM_POW2, sigma};
	PvdaGlweParams params_in          = bm_glwe_params(NBASE, KBASE, KAPPABASE, NLIMBSBASE);
	PvdaGgswParams params_ggsw        = bm_ggsw_params(&params_in, params_glwe);

	PvdaGlweSk* sk          = pvda_glwe_sk_new(params_glwe);
	PvdaGlweSkPrep* sk_prep = pvda_glwe_sk_prep_new(module, params_glwe);
	PvdaZnx* m              = pvda_znx_new(params_glwe->nn);
	PvdaGlwe* glwe_input    = pvda_glwe_new(module, params_glwe);
	PvdaGlwe* glwe_computed = pvda_glwe_new(module, params_glwe);
	PvdaGgsw* ggsw          = pvda_ggsw_new(module, &params_ggsw);
	PvdaGgswPrep* ggsw_prep = pvda_ggsw_prep_new(module, &params_ggsw);
	PvdaBiv* result_biv     = pvda_biv_new(module, params_glwe->nb_limbs_mask, params_glwe->log2_base);
	PvdaRnx* result_univ    = pvda_rnx_new(params_glwe->nn);
	PvdaRnx* m_glwe         = pvda_rnx_new(params_glwe->nn);

	pvda_glwe_sk_sample_uniform(pvdai_backend_get_rng(module), sk, 3);
	pvda_glwe_sk_prepare(module, sk_prep, sk);

	pvda_znx_sample_uniform_pow2(pvdai_backend_get_rng(module), m, 4);
	rnx_random_vec(module, m_glwe, params_glwe);
	pvda_ggsw_encrypt(module, pvdai_backend_get_rng(module), ggsw, sk_prep, m, &noise);
	pvda_ggsw_prepare(module, ggsw_prep, ggsw);
	bm_glwe_encrypt_rnx(module, &glwe_input->v, sk_prep, m_glwe, &noise);

	for (auto _ : state)
	{
		pvda_glwe_external_product(module, &glwe_computed->v, &glwe_input->v, ggsw_prep);
		benchmark::DoNotOptimize(&glwe_computed->v);
	}

	pvda_glwe_sk_free(sk);
	pvda_glwe_sk_prep_free(sk_prep);
	pvda_znx_free(m);
	pvda_glwe_free(glwe_input);
	pvda_glwe_free(glwe_computed);
	pvda_ggsw_free(ggsw);
	pvda_ggsw_prep_free(ggsw_prep);
	pvda_biv_free(result_biv);
	pvda_rnx_free(result_univ);
	pvda_rnx_free(m_glwe);

	pvda_backend_free(module);
}

BENCHMARK(bench_ggsw_prepared_prod);

void bench_ggsw_prepare(benchmark::State& state)
{
	double sigma = ldexp(1.0, 4 - (LBASE)*KAPPABASE);

	PvdaBackend* module               = pvda_backend_new_spqlios(NBASE);
	PvdaGlweParams params_glwe_val    = bm_glwe_params(NBASE, KBASE, KAPPABASE, NLIMBSBASE);
	const PvdaGlweParams* params_glwe = &params_glwe_val;
	PvdaNoise noise                   = {PVDA_NOISE_UNIFORM_POW2, sigma};
	PvdaGlweParams params_in          = bm_glwe_params(NBASE, KBASE, KAPPABASE, NLIMBSBASE);
	PvdaGgswParams params_ggsw        = bm_ggsw_params(&params_in, params_glwe);

	PvdaGlweSk* sk          = pvda_glwe_sk_new(params_glwe);
	PvdaGlweSkPrep* sk_prep = pvda_glwe_sk_prep_new(module, params_glwe);
	PvdaZnx* m              = pvda_znx_new(params_glwe->nn);
	PvdaGgsw* ggsw          = pvda_ggsw_new(module, &params_ggsw);
	PvdaGgswPrep* ggsw_prep = pvda_ggsw_prep_new(module, &params_ggsw);
	PvdaBiv* result_biv     = pvda_biv_new(module, params_glwe->nb_limbs_mask, params_glwe->log2_base);
	PvdaRnx* result_univ    = pvda_rnx_new(params_glwe->nn);

	pvda_glwe_sk_sample_uniform(pvdai_backend_get_rng(module), sk, 3);
	pvda_glwe_sk_prepare(module, sk_prep, sk);

	pvda_znx_sample_uniform_pow2(pvdai_backend_get_rng(module), m, 4);
	pvda_ggsw_encrypt(module, pvdai_backend_get_rng(module), ggsw, sk_prep, m, &noise);

	for (auto _ : state)
	{
		pvda_ggsw_prepare(module, ggsw_prep, ggsw);
		benchmark::DoNotOptimize(ggsw_prep);
	}

	pvda_glwe_sk_free(sk);
	pvda_glwe_sk_prep_free(sk_prep);
	pvda_znx_free(m);
	pvda_ggsw_free(ggsw);
	pvda_ggsw_prep_free(ggsw_prep);
	pvda_biv_free(result_biv);
	pvda_rnx_free(result_univ);

	pvda_backend_free(module);
}

BENCHMARK(bench_ggsw_prepare);
