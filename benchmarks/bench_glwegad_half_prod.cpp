#include <benchmark/benchmark.h>

#include <cmath>

extern "C" {
#include "adapter/backend_internal.h"
#include "pvda/ggsw/gadget.h"
#include "pvda/ggsw/params.h"
#include "pvda/glwe/params.h"
#include "pvda/glwe/sk.h"
#include "pvda/poly/biv.h"
#include "pvda/poly/sample.h"
#include "pvda/poly/univ.h"
}

#include "params.h"
#include "utils.hpp"
#define MBITS 12  //Bit size of m
#define UBITS 6   //Bit size of u

void bench_glwegad_half_prod(benchmark::State& state)
{
	PvdaBackend* module                = pvda_backend_new_spqlios(NBASE);
	PvdaGlweParams params_glwe_val     = bm_glwe_params(NBASE, KBASE, KAPPABASE, NLIMBSBASE);
	const PvdaGlweParams* params_glwe  = &params_glwe_val;
	PvdaNoise noise                    = {PVDA_NOISE_UNIFORM_POW2, SIGMABASE};
	PvdaGadgetParams params_glwegadget = bm_gadget_params(params_glwe, KAPPABASE, LBASE);

	PvdaGlweSk* sk               = pvda_glwe_sk_new(params_glwe);
	PvdaGlweSkPrep* sk_prep      = pvda_glwe_sk_prep_new(module, params_glwe);
	PvdaGlwe* glwe               = pvda_glwe_new(module, params_glwe);
	PvdaGadget* glwegadget_ct    = pvda_gadget_new(module, &params_glwegadget);
	PvdaGadgetPrep* glwegad_prep = pvda_gadget_prep_new(module, &params_glwegadget);
	PvdaZnx* u_univ              = pvda_znx_new(params_glwe->nn);
	PvdaTnx* m_univ_tnx          = pvda_tnx_new(params_glwe->nn);
	PvdaBiv* m                   = pvda_biv_new(module, params_glwe->nb_limbs_mask, params_glwe->log2_base);

	pvda_glwe_sk_sample_uniform(pvdai_backend_get_rng(module), sk, SKBITS);
	pvda_glwe_sk_prepare(module, sk_prep, sk);
	pvda_znx_sample_uniform_pow2(pvdai_backend_get_rng(module), u_univ, UBITS);
	PvdaZnx m_univ_tnx_znx = {m_univ_tnx->nn, (int64_t*)m_univ_tnx->ptr};
	pvda_znx_sample_uniform_pow2(pvdai_backend_get_rng(module), &m_univ_tnx_znx, MBITS);
	pvda_tnx_to_biv(module, &m->v, m_univ_tnx, 0);

	pvda_gadget_encrypt(module, pvdai_backend_get_rng(module), glwegadget_ct, sk_prep, u_univ, &noise);
	pvda_gadget_prepare(module, glwegad_prep, glwegadget_ct);

	for (auto _ : state)
	{
		pvda_biv_gadget_product(module, &glwe->v, &m->v, glwegad_prep);
		benchmark::DoNotOptimize(&glwe->v);
	}

	pvda_biv_free(m);
	pvda_znx_free(u_univ);
	pvda_tnx_free(m_univ_tnx);

	pvda_gadget_free(glwegadget_ct);
	pvda_gadget_prep_free(glwegad_prep);
	pvda_glwe_free(glwe);

	pvda_glwe_sk_free(sk);
	pvda_glwe_sk_prep_free(sk_prep);
	pvda_backend_free(module);
}

BENCHMARK(bench_glwegad_half_prod);

void bench_glwegad_half_prod_dft(benchmark::State& state)
{
	PvdaBackend* module                = pvda_backend_new_spqlios(NBASE);
	PvdaGlweParams params_glwe_val     = bm_glwe_params(NBASE, KBASE, KAPPABASE, NLIMBSBASE);
	const PvdaGlweParams* params_glwe  = &params_glwe_val;
	PvdaNoise noise                    = {PVDA_NOISE_UNIFORM_POW2, SIGMABASE};
	PvdaGadgetParams params_glwegadget = bm_gadget_params(params_glwe, KAPPABASE, LBASE);

	PvdaGlweSk* sk               = pvda_glwe_sk_new(params_glwe);
	PvdaGlweSkPrep* sk_prep      = pvda_glwe_sk_prep_new(module, params_glwe);
	PvdaGlwe* glwe               = pvda_glwe_new(module, params_glwe);
	PvdaGlweDft* glwe_dft        = pvda_glwe_dft_new(module, params_glwe);
	PvdaGadget* glwegadget_ct    = pvda_gadget_new(module, &params_glwegadget);
	PvdaGadgetPrep* glwegad_prep = pvda_gadget_prep_new(module, &params_glwegadget);
	PvdaZnx* u_univ              = pvda_znx_new(params_glwe->nn);
	PvdaTnx* m_univ_tnx          = pvda_tnx_new(params_glwe->nn);
	PvdaBiv* m                   = pvda_biv_new(module, params_glwe->nb_limbs_mask, params_glwe->log2_base);
	PvdaBivDft* m_dft            = pvda_biv_dft_new(module, params_glwe->nb_limbs_mask);

	pvda_glwe_sk_sample_uniform(pvdai_backend_get_rng(module), sk, SKBITS);
	pvda_glwe_sk_prepare(module, sk_prep, sk);
	pvda_znx_sample_uniform_pow2(pvdai_backend_get_rng(module), u_univ, UBITS);
	PvdaZnx m_univ_tnx_znx = {m_univ_tnx->nn, (int64_t*)m_univ_tnx->ptr};
	pvda_znx_sample_uniform_pow2(pvdai_backend_get_rng(module), &m_univ_tnx_znx, MBITS);
	pvda_tnx_to_biv(module, &m->v, m_univ_tnx, 0);
	pvda_biv_coef_to_dft(module, m_dft, &m->v, params_glwe->nb_limbs_mask);

	pvda_gadget_encrypt(module, pvdai_backend_get_rng(module), glwegadget_ct, sk_prep, u_univ, &noise);
	pvda_gadget_prepare(module, glwegad_prep, glwegadget_ct);

	for (auto _ : state)
	{
		pvda_biv_dft_gadget_product(module, glwe_dft, m_dft, glwegad_prep);
		benchmark::DoNotOptimize(&glwe->v);
	}

	pvda_biv_free(m);
	pvda_biv_dft_free(module, m_dft);
	pvda_znx_free(u_univ);
	pvda_tnx_free(m_univ_tnx);

	pvda_gadget_free(glwegadget_ct);
	pvda_gadget_prep_free(glwegad_prep);
	pvda_glwe_free(glwe);
	pvda_glwe_dft_free(glwe_dft);

	pvda_glwe_sk_free(sk);
	pvda_glwe_sk_prep_free(sk_prep);
	pvda_backend_free(module);
}

BENCHMARK(bench_glwegad_half_prod_dft);

void bench_glwegad_half_prod_prep(benchmark::State& state)
{
	PvdaBackend* module                = pvda_backend_new_spqlios(NBASE);
	PvdaGlweParams params_glwe_val     = bm_glwe_params(NBASE, KBASE, KAPPABASE, NLIMBSBASE);
	const PvdaGlweParams* params_glwe  = &params_glwe_val;
	PvdaNoise noise                    = {PVDA_NOISE_UNIFORM_POW2, SIGMABASE};
	PvdaGadgetParams params_glwegadget = bm_gadget_params(params_glwe, KAPPABASE, LBASE);

	PvdaGlweSk* sk               = pvda_glwe_sk_new(params_glwe);
	PvdaGlweSkPrep* sk_prep      = pvda_glwe_sk_prep_new(module, params_glwe);
	PvdaGlwe* glwe               = pvda_glwe_new(module, params_glwe);
	PvdaGlweDft* glwe_dft        = pvda_glwe_dft_new(module, params_glwe);
	PvdaGadget* glwegadget_ct    = pvda_gadget_new(module, &params_glwegadget);
	PvdaGadgetPrep* glwegad_prep = pvda_gadget_prep_new(module, &params_glwegadget);
	PvdaZnx* u_univ              = pvda_znx_new(params_glwe->nn);
	PvdaTnx* m_univ_tnx          = pvda_tnx_new(params_glwe->nn);
	PvdaBiv* m                   = pvda_biv_new(module, params_glwe->nb_limbs_mask, params_glwe->log2_base);
	PvdaBivPrep* m_prep          = pvda_biv_prep_new(module, params_glwe->nb_limbs_mask);

	pvda_glwe_sk_sample_uniform(pvdai_backend_get_rng(module), sk, SKBITS);
	pvda_glwe_sk_prepare(module, sk_prep, sk);
	pvda_znx_sample_uniform_pow2(pvdai_backend_get_rng(module), u_univ, UBITS);
	PvdaZnx m_univ_tnx_znx = {m_univ_tnx->nn, (int64_t*)m_univ_tnx->ptr};
	pvda_znx_sample_uniform_pow2(pvdai_backend_get_rng(module), &m_univ_tnx_znx, MBITS);
	pvda_tnx_to_biv(module, &m->v, m_univ_tnx, 0);
	pvda_biv_coef_to_prep(module, m_prep, &m->v, params_glwe->nb_limbs_mask);

	pvda_gadget_encrypt(module, pvdai_backend_get_rng(module), glwegadget_ct, sk_prep, u_univ, &noise);
	pvda_gadget_prepare(module, glwegad_prep, glwegadget_ct);

	for (auto _ : state)
	{
		pvda_biv_prep_gadget_product(module, glwe_dft, m_prep, glwegad_prep);
		benchmark::DoNotOptimize(&glwe->v);
	}

	pvda_biv_free(m);
	pvda_biv_prep_free(module, m_prep);
	pvda_znx_free(u_univ);
	pvda_tnx_free(m_univ_tnx);

	pvda_gadget_free(glwegadget_ct);
	pvda_gadget_prep_free(glwegad_prep);
	pvda_glwe_free(glwe);
	pvda_glwe_dft_free(glwe_dft);

	pvda_glwe_sk_free(sk);
	pvda_glwe_sk_prep_free(sk_prep);
	pvda_backend_free(module);
}

BENCHMARK(bench_glwegad_half_prod_prep);
