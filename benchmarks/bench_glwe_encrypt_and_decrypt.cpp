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

void bench_enc_dec_rnx(benchmark::State& state)
{
	PvdaBackend* module               = pvda_backend_new_spqlios(NBASE);
	PvdaGlweParams params_glwe_val    = bm_glwe_params(NBASE, KBASE, KAPPABASE, NLIMBSBASE);
	const PvdaGlweParams* params_glwe = &params_glwe_val;
	PvdaNoise noise                   = {PVDA_NOISE_UNIFORM_POW2, SIGMABASE};

	PvdaGlweSk* sk          = pvda_glwe_sk_new(params_glwe);
	PvdaGlweSkPrep* sk_prep = pvda_glwe_sk_prep_new(module, params_glwe);
	PvdaRnx* m              = pvda_rnx_new(params_glwe->nn);
	PvdaGlwe* glwe_computed = pvda_glwe_new(module, params_glwe);
	PvdaBiv* result_biv     = pvda_biv_new(module, params_glwe->nb_limbs_mask, params_glwe->log2_base);
	PvdaRnx* result_univ    = pvda_rnx_new(params_glwe->nn);

	pvda_glwe_sk_sample_uniform(pvdai_backend_get_rng(module), sk, SKBITS);
	pvda_glwe_sk_prepare(module, sk_prep, sk);

	rnx_random_vec(module, m, params_glwe);

	for (auto _ : state)
	{
		bm_glwe_encrypt_rnx(module, &glwe_computed->v, sk_prep, m, &noise);
		pvda_glwe_decrypt(module, &result_biv->v, sk_prep, &glwe_computed->v);
		pvda_biv_to_rnx(module, result_univ, &result_biv->v, 0);
		benchmark::DoNotOptimize(result_univ);
	}

	pvda_rnx_free(m);
	pvda_glwe_free(glwe_computed);
	pvda_glwe_sk_free(sk);
	pvda_glwe_sk_prep_free(sk_prep);
	pvda_biv_free(result_biv);
	pvda_rnx_free(result_univ);
	pvda_backend_free(module);
}

BENCHMARK(bench_enc_dec_rnx);
