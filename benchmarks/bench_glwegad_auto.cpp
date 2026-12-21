
#include <benchmark/benchmark.h>

#include <cmath>

extern "C" {
#include "adapter/backend_internal.h"
#include "ggsw_arithmetic.h"
#include "ggsw_params.h"
#include "glwegadget_arithmetic.h"
#include "pvda/glwe/glwe.h"
#include "pvda/glwe/params.h"
#include "pvda/glwe/sk.h"
#include "pvda/poly/biv.h"
#include "pvda/poly/sample.h"
#include "pvda/poly/univ.h"
}

#include "params.h"
#include "utils.hpp"

void bench_glwegad_auto(benchmark::State& state)
{
	PvdaBackend* module                 = pvda_backend_new_spqlios(NBASE);
	PvdaGlweParams params_glwe_val      = bm_glwe_params(NBASE, KBASE, KAPPABASE, NLIMBSBASE);
	const PvdaGlweParams* params_glwe   = &params_glwe_val;
	PvdaNoise noise                     = {PVDA_NOISE_UNIFORM_POW2, SIGMABASE};
	GGSWParams* params_ggsw             = new_ggsw_params(params_glwe, KBASE, KAPPABASE, NLIMBSBASE);
	GLWEGadgetParams* params_glwegadget = new_glwegadget_params(params_glwe, KAPPABASE, LBASE);

	PvdaGlweSk* sk                        = pvda_glwe_sk_new(params_glwe);
	PvdaGlweSkPrep* sk_prep               = pvda_glwe_sk_prep_new(module, params_glwe);
	GLWEAutomorphismKey* automorphism_key = new_automorphism_key(module, params_glwegadget);

	PvdaTnx* m_univ_tnx     = pvda_tnx_new(params_glwe->nn);
	PvdaTnx* m_expected_tnx = pvda_tnx_new(params_glwe->nn);
	PvdaTnx* m_observed_tnx = pvda_tnx_new(params_glwe->nn);
	PvdaBiv* m_auto         = pvda_biv_new(module, params_glwe->nb_limbs_mask, params_glwe->log2_base);
	PvdaGlwe* glwe_ct       = pvda_glwe_new(module, params_glwe);
	PvdaGlwe* glwe_res      = pvda_glwe_new(module, params_glwe);
	PvdaGlwe* glwe_norm     = pvda_glwe_new(module, params_glwe);

	pvda_glwe_sk_sample_uniform(pvdai_backend_get_rng(module), sk, 3);
	pvda_glwe_sk_prepare(module, sk_prep, sk);

	pvda_tnx_sample_uniform(pvdai_backend_get_rng(module), m_univ_tnx);
	bm_glwe_encrypt_tnx(module, &glwe_ct->v, sk_prep, m_univ_tnx, &noise);

	int auto_p = 7;

	glwe_automorphism_key_generate(module, automorphism_key, sk_prep, auto_p, &noise);

	for (auto _ : state)
	{
		glwegadget_automorphism(module, &glwe_res->v, automorphism_key, &glwe_ct->v);
		benchmark::DoNotOptimize(&glwe_res->v);
	}

	pvda_glwe_sk_free(sk);
	pvda_glwe_sk_prep_free(sk_prep);
	delete_automorphism_key(automorphism_key);

	pvda_tnx_free(m_univ_tnx);
	pvda_tnx_free(m_observed_tnx);
	pvda_tnx_free(m_expected_tnx);
	pvda_glwe_free(glwe_ct);
	pvda_glwe_free(glwe_norm);
	pvda_glwe_free(glwe_res);

	pvda_biv_free(m_auto);

	pvda_backend_free(module);
	delete_ggsw_params(params_ggsw);
	delete_glwegadget_params(params_glwegadget);
}

BENCHMARK(bench_glwegad_auto);

void bench_glwegad_auto_norm(benchmark::State& state)
{
	PvdaBackend* module                 = pvda_backend_new_spqlios(NBASE);
	PvdaGlweParams params_glwe_val      = bm_glwe_params(NBASE, KBASE, KAPPABASE, NLIMBSBASE);
	const PvdaGlweParams* params_glwe   = &params_glwe_val;
	PvdaNoise noise                     = {PVDA_NOISE_UNIFORM_POW2, SIGMABASE};
	GGSWParams* params_ggsw             = new_ggsw_params(params_glwe, KBASE, KAPPABASE, NLIMBSBASE);
	GLWEGadgetParams* params_glwegadget = new_glwegadget_params(params_glwe, KAPPABASE, LBASE);

	PvdaGlweSk* sk                        = pvda_glwe_sk_new(params_glwe);
	PvdaGlweSkPrep* sk_prep               = pvda_glwe_sk_prep_new(module, params_glwe);
	GLWEAutomorphismKey* automorphism_key = new_automorphism_key(module, params_glwegadget);

	PvdaTnx* m_univ_tnx     = pvda_tnx_new(params_glwe->nn);
	PvdaTnx* m_expected_tnx = pvda_tnx_new(params_glwe->nn);
	PvdaTnx* m_observed_tnx = pvda_tnx_new(params_glwe->nn);
	PvdaBiv* m_auto         = pvda_biv_new(module, params_glwe->nb_limbs_mask, params_glwe->log2_base);
	PvdaGlwe* glwe_ct       = pvda_glwe_new(module, params_glwe);
	PvdaGlwe* glwe_res      = pvda_glwe_new(module, params_glwe);
	PvdaGlwe* glwe_norm     = pvda_glwe_new(module, params_glwe);

	pvda_glwe_sk_sample_uniform(pvdai_backend_get_rng(module), sk, 3);
	pvda_glwe_sk_prepare(module, sk_prep, sk);

	pvda_tnx_sample_uniform(pvdai_backend_get_rng(module), m_univ_tnx);
	bm_glwe_encrypt_tnx(module, &glwe_ct->v, sk_prep, m_univ_tnx, &noise);

	int auto_p = 7;

	glwe_automorphism_key_generate(module, automorphism_key, sk_prep, auto_p, &noise);

	for (auto _ : state)
	{
		glwegadget_automorphism(module, &glwe_res->v, automorphism_key, &glwe_ct->v);
		pvda_glwe_normalize(module, &glwe_ct->v, &glwe_ct->v);
		benchmark::DoNotOptimize(&glwe_res->v);
	}

	pvda_glwe_sk_free(sk);
	pvda_glwe_sk_prep_free(sk_prep);
	delete_automorphism_key(automorphism_key);

	pvda_tnx_free(m_univ_tnx);
	pvda_tnx_free(m_observed_tnx);
	pvda_tnx_free(m_expected_tnx);
	pvda_glwe_free(glwe_ct);
	pvda_glwe_free(glwe_norm);
	pvda_glwe_free(glwe_res);

	pvda_biv_free(m_auto);

	pvda_backend_free(module);
	delete_ggsw_params(params_ggsw);
	delete_glwegadget_params(params_glwegadget);
}

BENCHMARK(bench_glwegad_auto_norm);
