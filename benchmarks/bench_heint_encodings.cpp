
#include <benchmark/benchmark.h>

#include <cstring>

extern "C" {
#include "pvda/adapter/backend.h"
#include "pvda/glwe/params.h"
#include "pvda/poly/biv.h"
#include "pvda/poly/univ.h"
#include "schemes/heint.h"
}

#include "params.h"
#include "utils.hpp"

void bench_heint_encoding(benchmark::State& state)
{
	PvdaBackend* module               = pvda_backend_new_spqlios(NBASE);
	PvdaGlweParams params_glwe_val    = bm_glwe_params(NBASE, KBASE, KAPPABASE, NLIMBSBASE);
	const PvdaGlweParams* params_glwe = &params_glwe_val;
	PvdaNoise noise                   = {PVDA_NOISE_UNIFORM_POW2, SIGMABASE};

	PvdaTnx* initial_vec = pvda_tnx_new(params_glwe->nn);
	PvdaBiv* interm_vec  = pvda_biv_new(module, params_glwe->nb_limbs_mask, params_glwe->log2_base);
	PvdaTnx* tmp_tnx     = pvda_tnx_new(params_glwe->nn);

	memset(initial_vec->ptr, 0, initial_vec->nn * sizeof(*initial_vec->ptr));
	uint64_t nn = params_glwe->nn;

	for (auto _ : state)
	{
		heint_encode(module, params_glwe, &interm_vec->v, nn, TBASE, initial_vec->ptr);
		benchmark::DoNotOptimize(&interm_vec->v);
	}

	pvda_tnx_free(initial_vec);
	pvda_biv_free(interm_vec);
	pvda_tnx_free(tmp_tnx);

	pvda_backend_free(module);
}
BENCHMARK(bench_heint_encoding);

void bench_heint_decoding(benchmark::State& state)
{
	PvdaBackend* module               = pvda_backend_new_spqlios(NBASE);
	PvdaGlweParams params_glwe_val    = bm_glwe_params(NBASE, KBASE, KAPPABASE, NLIMBSBASE);
	const PvdaGlweParams* params_glwe = &params_glwe_val;
	PvdaNoise noise                   = {PVDA_NOISE_UNIFORM_POW2, SIGMABASE};

	PvdaTnx* final_vec  = pvda_tnx_new(params_glwe->nn);
	PvdaBiv* interm_vec = pvda_biv_new(module, params_glwe->nb_limbs_mask, params_glwe->log2_base);
	pvda_biv_zero(module, &interm_vec->v);
	PvdaTnx* tmp_tnx = pvda_tnx_new(params_glwe->nn);

	uint64_t nn = params_glwe->nn;

	for (auto _ : state)
	{
		heint_decode(module, params_glwe, final_vec->ptr, nn, TBASE, &interm_vec->v);
		benchmark::DoNotOptimize(final_vec);
	}

	pvda_tnx_free(final_vec);
	pvda_biv_free(interm_vec);
	pvda_tnx_free(tmp_tnx);

	pvda_backend_free(module);
}

BENCHMARK(bench_heint_decoding);
