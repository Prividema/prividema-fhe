
#include <benchmark/benchmark.h>

#include <cstring>

extern "C" {
#include "glwe_params.h"
#include "pvda/adapter/backend.h"
#include "pvda/poly/biv.h"
#include "pvda/poly/univ.h"
#include "schemes/heint.h"
}

#include "params.h"

void bench_heint_encoding(benchmark::State& state)
{
	PvdaBackend* module = pvda_backend_new_spqlios(NBASE);
	GLWEParams* params_glwe =
	    new_glwe_params(NBASE, KBASE, KAPPABASE, NLIMBSBASE, SIGMABASE, NOISE_UNIFORM_POWER_OF_TWO);

	PvdaTnx* initial_vec = pvda_tnx_new(params_glwe->nn);
	PvdaBiv* interm_vec  = pvda_biv_new(module, glwe_params_l_a(params_glwe), params_glwe->kappa);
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

	delete_glwe_params(params_glwe);
	pvda_backend_free(module);
}
BENCHMARK(bench_heint_encoding);

void bench_heint_decoding(benchmark::State& state)
{
	PvdaBackend* module = pvda_backend_new_spqlios(NBASE);
	GLWEParams* params_glwe =
	    new_glwe_params(NBASE, KBASE, KAPPABASE, NLIMBSBASE, SIGMABASE, NOISE_UNIFORM_POWER_OF_TWO);

	PvdaTnx* final_vec  = pvda_tnx_new(params_glwe->nn);
	PvdaBiv* interm_vec = pvda_biv_new(module, glwe_params_l_a(params_glwe), params_glwe->kappa);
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

	delete_glwe_params(params_glwe);
	pvda_backend_free(module);
}

BENCHMARK(bench_heint_decoding);
