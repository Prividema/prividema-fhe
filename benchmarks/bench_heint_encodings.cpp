
#include <benchmark/benchmark.h>

#include <cstring>

extern "C" {
#include "pvda/adapter/backend.h"
#include "pvda/glwe/params.h"
#include "pvda/heint/encoder.h"
#include "pvda/poly/biv.h"
#include "pvda/poly/univ.h"
}

#include "params.h"
#include "utils.hpp"

void bench_heint_encoding(benchmark::State& state)
{
	const BmEncodingParams& sizes     = HEINT_PARAMS[state.range(0)];
	PvdaBackend* module               = pvda_backend_new_spqlios(sizes.nn);
	PvdaGlweParams params_glwe_val    = bm_glwe_params(sizes.nn, 1, sizes.log2_base, 2 * sizes.nb_limbs);
	const PvdaGlweParams* params_glwe = &params_glwe_val;

	PvdaTnx* initial_vec = pvda_tnx_new(params_glwe->nn);
	PvdaBiv* interm_vec  = pvda_biv_new(module, params_glwe->nb_limbs_mask, params_glwe->log2_base);
	PvdaTnx* tmp_tnx     = pvda_tnx_new(params_glwe->nn);

	memset(initial_vec->ptr, 0, initial_vec->nn * sizeof(*initial_vec->ptr));
	PvdaHeintEncoder* encoder = pvda_heint_encoder_new(params_glwe->nn, HEINT_T);

	for (auto _ : state)
	{
		pvda_heint_encode(module, &interm_vec->v, encoder, initial_vec->ptr);
		benchmark::DoNotOptimize(&interm_vec->v);
	}

	pvda_tnx_free(initial_vec);
	pvda_biv_free(interm_vec);
	pvda_tnx_free(tmp_tnx);

	pvda_heint_encoder_free(encoder);
	pvda_backend_free(module);
}
BENCHMARK(bench_heint_encoding)->Arg(0);

void bench_heint_decoding(benchmark::State& state)
{
	const BmEncodingParams& sizes     = HEINT_PARAMS[state.range(0)];
	PvdaBackend* module               = pvda_backend_new_spqlios(sizes.nn);
	PvdaGlweParams params_glwe_val    = bm_glwe_params(sizes.nn, 1, sizes.log2_base, 2 * sizes.nb_limbs);
	const PvdaGlweParams* params_glwe = &params_glwe_val;

	PvdaTnx* final_vec  = pvda_tnx_new(params_glwe->nn);
	PvdaBiv* interm_vec = pvda_biv_new(module, params_glwe->nb_limbs_mask, params_glwe->log2_base);
	pvda_biv_zero(module, &interm_vec->v);
	PvdaTnx* tmp_tnx = pvda_tnx_new(params_glwe->nn);

	PvdaHeintEncoder* encoder = pvda_heint_encoder_new(params_glwe->nn, HEINT_T);

	for (auto _ : state)
	{
		pvda_heint_decode(module, final_vec->ptr, encoder, &interm_vec->v);
		benchmark::DoNotOptimize(final_vec);
	}

	pvda_tnx_free(final_vec);
	pvda_biv_free(interm_vec);
	pvda_tnx_free(tmp_tnx);

	pvda_heint_encoder_free(encoder);
	pvda_backend_free(module);
}

BENCHMARK(bench_heint_decoding)->Arg(0);
