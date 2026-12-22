#include <benchmark/benchmark.h>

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
#define MSGBITS 4  //Bit size of the message coefficients

void bench_glwegad_encrypt(benchmark::State& state)
{
	PvdaBackend* module                = pvda_backend_new_spqlios(NBASE);
	PvdaGlweParams params_glwe_val     = bm_glwe_params(NBASE, KBASE, KAPPABASE, NLIMBSBASE);
	const PvdaGlweParams* params_glwe  = &params_glwe_val;
	PvdaNoise noise                    = {PVDA_NOISE_UNIFORM_POW2, SIGMABASE};
	PvdaGadgetParams params_glwegadget = bm_gadget_params(params_glwe, KAPPABASE, LBASE);

	PvdaGlweSk* sk               = pvda_glwe_sk_new(params_glwe);
	PvdaGlweSkPrep* sk_prep      = pvda_glwe_sk_prep_new(module, params_glwe);
	PvdaZnx* m                   = pvda_znx_new(params_glwe->nn);
	PvdaGadget* glwegad_computed = pvda_gadget_new(module, &params_glwegadget);
	PvdaBiv* result_biv          = pvda_biv_new(module, params_glwe->nb_limbs_mask, params_glwe->log2_base);
	PvdaRnx* result_univ         = pvda_rnx_new(params_glwe->nn);

	pvda_glwe_sk_sample_uniform(pvdai_backend_get_rng(module), sk, SKBITS);
	pvda_glwe_sk_prepare(module, sk_prep, sk);

	pvda_znx_sample_uniform_pow2(pvdai_backend_get_rng(module), m, MSGBITS);

	for (auto _ : state)
	{
		pvda_gadget_encrypt(module, pvdai_backend_get_rng(module), glwegad_computed, sk_prep, m, &noise);
		benchmark::DoNotOptimize(glwegad_computed);
	}

	pvda_znx_free(m);
	pvda_glwe_sk_free(sk);
	pvda_glwe_sk_prep_free(sk_prep);
	pvda_biv_free(result_biv);
	pvda_rnx_free(result_univ);
	pvda_gadget_free(glwegad_computed);
	pvda_backend_free(module);
}

BENCHMARK(bench_glwegad_encrypt);
