
#include <benchmark/benchmark.h>

#include <cstring>

extern "C" {
#include "hefp/encoder_private.h"
#include "pvda/adapter/backend.h"
#include "pvda/glwe/params.h"
#include "pvda/hefp/encoder.h"
#include "pvda/poly/biv.h"
#include "pvda/poly/univ.h"
}

#include "params.h"
#include "utils.hpp"

void bench_hefp_encoding(benchmark::State& state)
{
	const BmEncodingParams& sizes     = HEFP_PARAMS[state.range(0)];
	PvdaBackend* module               = pvda_backend_new_spqlios(sizes.nn);
	PvdaGlweParams params_glwe_val    = bm_glwe_params(sizes.nn, 1, sizes.log2_base, 2 * sizes.nb_limbs);
	const PvdaGlweParams* params_glwe = &params_glwe_val;

	PvdaRnx* initial_vec = pvda_rnx_new(params_glwe->nn);
	PvdaBiv* interm_vec  = pvda_biv_new(module, params_glwe->nb_limbs_mask, params_glwe->log2_base);
	PvdaTnx* tmp_tnx     = pvda_tnx_new(params_glwe->nn);

	memset(initial_vec->ptr, 0, initial_vec->nn * sizeof(*initial_vec->ptr));
	uint64_t nn              = params_glwe->nn;
	PvdaHefpEncoder* encoder = pvda_hefp_encoder_new(nn);

	for (auto _ : state)
	{
		pvda_hefp_encode(module, &interm_vec->v, encoder, (PvdaComplex*)initial_vec->ptr, nn / 2, 0);
		benchmark::DoNotOptimize(&interm_vec->v);
	}

	pvda_rnx_free(initial_vec);
	pvda_biv_free(interm_vec);
	pvda_tnx_free(tmp_tnx);

	pvda_hefp_encoder_free(encoder);
	pvda_backend_free(module);
}

BENCHMARK(bench_hefp_encoding)->DenseRange(0, 1);

void bench_hefp_decoding(benchmark::State& state)
{
	const BmEncodingParams& sizes     = HEFP_PARAMS[state.range(0)];
	PvdaBackend* module               = pvda_backend_new_spqlios(sizes.nn);
	PvdaGlweParams params_glwe_val    = bm_glwe_params(sizes.nn, 1, sizes.log2_base, 2 * sizes.nb_limbs);
	const PvdaGlweParams* params_glwe = &params_glwe_val;

	PvdaRnx* final_vec  = pvda_rnx_new(params_glwe->nn);
	PvdaBiv* interm_vec = pvda_biv_new(module, params_glwe->nb_limbs_mask, params_glwe->log2_base);
	PvdaTnx* tmp_tnx    = pvda_tnx_new(params_glwe->nn);

	uint64_t nn              = params_glwe->nn;
	PvdaHefpEncoder* encoder = pvda_hefp_encoder_new(nn);

	for (auto _ : state)
	{
		pvda_hefp_decode(module, (PvdaComplex*)final_vec->ptr, encoder, &interm_vec->v, nn / 2, 0);
		benchmark::DoNotOptimize(final_vec);
	}

	pvda_rnx_free(final_vec);
	pvda_biv_free(interm_vec);
	pvda_tnx_free(tmp_tnx);

	pvda_hefp_encoder_free(encoder);
	pvda_backend_free(module);
}

BENCHMARK(bench_hefp_decoding)->DenseRange(0, 1);

void bench_hefp_decoding_fft(benchmark::State& state)
{
	const BmEncodingParams& sizes     = HEFP_PARAMS[state.range(0)];
	PvdaBackend* module               = pvda_backend_new_spqlios(sizes.nn);
	PvdaGlweParams params_glwe_val    = bm_glwe_params(sizes.nn, 1, sizes.log2_base, 2 * sizes.nb_limbs);
	const PvdaGlweParams* params_glwe = &params_glwe_val;

	PvdaRnx* final_vec   = pvda_rnx_new(params_glwe->nn);
	PvdaRnx* initial_vec = pvda_rnx_new(params_glwe->nn);
	memset(initial_vec->ptr, 0, initial_vec->nn * sizeof(*initial_vec->ptr));

	uint64_t nn              = params_glwe->nn;
	PvdaHefpEncoder* encoder = pvda_hefp_encoder_new(nn);

	for (auto _ : state)
	{
		pvdai_hefp_rnx_to_slots(encoder, (PvdaComplex*)final_vec->ptr, initial_vec, nn / 2);
		benchmark::DoNotOptimize(final_vec);
	}

	pvda_rnx_free(final_vec);
	pvda_rnx_free(initial_vec);

	pvda_hefp_encoder_free(encoder);
	pvda_backend_free(module);
}

BENCHMARK(bench_hefp_decoding_fft)->DenseRange(0, 1);
