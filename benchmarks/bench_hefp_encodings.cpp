
#include <benchmark/benchmark.h>

#include <cstring>

extern "C" {
#include "pvda/adapter/backend.h"
#include "pvda/glwe/params.h"
#include "pvda/poly/biv.h"
#include "pvda/poly/univ.h"
#include "schemes/hefp.h"
#include "schemes/hefp_private.h"
}

#include "params.h"
#include "utils.hpp"

void bench_hefp_encoding(benchmark::State& state)
{
	PvdaBackend* module               = pvda_backend_new_spqlios(NBASE);
	PvdaGlweParams params_glwe_val    = bm_glwe_params(NBASE, KBASE, KAPPABASE, NLIMBSBASE);
	const PvdaGlweParams* params_glwe = &params_glwe_val;
	PvdaNoise noise                   = {PVDA_NOISE_UNIFORM_POW2, SIGMABASE};

	PvdaRnx* initial_vec = pvda_rnx_new(params_glwe->nn);
	PvdaBiv* interm_vec  = pvda_biv_new(module, params_glwe->nb_limbs_mask, params_glwe->log2_base);
	PvdaTnx* tmp_tnx     = pvda_tnx_new(params_glwe->nn);

	memset(initial_vec->ptr, 0, initial_vec->nn * sizeof(*initial_vec->ptr));
	uint64_t nn = params_glwe->nn;

	for (auto _ : state)
	{
		hefp_encode(module, params_glwe, &interm_vec->v, nn / 2, 0, (PvdaComplex*)initial_vec->ptr);
		benchmark::DoNotOptimize(&interm_vec->v);
	}

	pvda_rnx_free(initial_vec);
	pvda_biv_free(interm_vec);
	pvda_tnx_free(tmp_tnx);

	pvda_backend_free(module);
}

BENCHMARK(bench_hefp_encoding);

void bench_hefp_decoding(benchmark::State& state)
{
	PvdaBackend* module               = pvda_backend_new_spqlios(NBASE);
	PvdaGlweParams params_glwe_val    = bm_glwe_params(NBASE, KBASE, KAPPABASE, NLIMBSBASE);
	const PvdaGlweParams* params_glwe = &params_glwe_val;
	PvdaNoise noise                   = {PVDA_NOISE_UNIFORM_POW2, SIGMABASE};

	PvdaRnx* final_vec  = pvda_rnx_new(params_glwe->nn);
	PvdaBiv* interm_vec = pvda_biv_new(module, params_glwe->nb_limbs_mask, params_glwe->log2_base);
	PvdaTnx* tmp_tnx    = pvda_tnx_new(params_glwe->nn);

	uint64_t nn = params_glwe->nn;

	for (auto _ : state)
	{
		hefp_decode(module, params_glwe, (PvdaComplex*)final_vec->ptr, nn / 2, 0, &interm_vec->v);
		benchmark::DoNotOptimize(final_vec);
	}

	pvda_rnx_free(final_vec);
	pvda_biv_free(interm_vec);
	pvda_tnx_free(tmp_tnx);

	pvda_backend_free(module);
}

BENCHMARK(bench_hefp_decoding);

void bench_hefp_decoding_fft(benchmark::State& state)
{
	PvdaBackend* module               = pvda_backend_new_spqlios(NBASE);
	PvdaGlweParams params_glwe_val    = bm_glwe_params(NBASE, KBASE, KAPPABASE, NLIMBSBASE);
	const PvdaGlweParams* params_glwe = &params_glwe_val;
	PvdaNoise noise                   = {PVDA_NOISE_UNIFORM_POW2, SIGMABASE};

	PvdaRnx* final_vec = pvda_rnx_new(params_glwe->nn);
	memset(final_vec->ptr, 0, final_vec->nn * sizeof(*final_vec->ptr));

	uint64_t nn = params_glwe->nn;

	for (auto _ : state)
	{
		hefp_decode_fft(module, (PvdaComplex*)final_vec->ptr, nn / 2);
		benchmark::DoNotOptimize(final_vec);
	}

	pvda_rnx_free(final_vec);

	pvda_backend_free(module);
}

BENCHMARK(bench_hefp_decoding_fft);

void bench_hefp_decoding_fft_slow(benchmark::State& state)
{
	PvdaBackend* module               = pvda_backend_new_spqlios(NBASE);
	PvdaGlweParams params_glwe_val    = bm_glwe_params(NBASE, KBASE, KAPPABASE, NLIMBSBASE);
	const PvdaGlweParams* params_glwe = &params_glwe_val;
	PvdaNoise noise                   = {PVDA_NOISE_UNIFORM_POW2, SIGMABASE};

	PvdaRnx* initial_vec = pvda_rnx_new(params_glwe->nn);
	PvdaRnx* final_vec   = pvda_rnx_new(params_glwe->nn);
	memset(initial_vec->ptr, 0, initial_vec->nn * sizeof(*initial_vec->ptr));

	uint64_t nn = params_glwe->nn;

	for (auto _ : state)
	{
		hefp_decode_slow_internal((PvdaComplex*)final_vec->ptr, nn / 2, initial_vec->ptr);
		benchmark::DoNotOptimize(final_vec);
	}

	pvda_rnx_free(initial_vec);
	pvda_rnx_free(final_vec);

	pvda_backend_free(module);
}

BENCHMARK(bench_hefp_decoding_fft_slow);
