#include <benchmark/benchmark.h>

#include <vector>

extern "C" {
#include "pvda/adapter/backend.h"
#include "pvda/ggsw/ggsw.h"
#include "pvda/glwe/glwe.h"
#include "pvda/glwe/sk.h"
#include "pvda/hebits/cmux.h"
#include "pvda/poly/univ.h"
}

#include "params.h"
#include "utils.hpp"

namespace {

/** @brief Encryptions of n messages, and of the bit 1. */
struct Inputs
{
	PvdaBackend* module;
	std::vector<PvdaGlwe*> ct;
	std::vector<PvdaGlweView> views;
	PvdaGgswPrep* bit;
	PvdaGlwe* res;

	Inputs(const BmCmuxParams& sizes, uint64_t n)
	{
		PvdaGlweParams row    = bm_glwe_params(sizes.nn, 1, sizes.log2_base, 2 * sizes.nb_limbs);
		PvdaGlweParams in     = bm_glwe_params(sizes.nn, 1, sizes.log2_base, 2 * sizes.nb_levels);
		PvdaGgswParams params = bm_ggsw_params(&in, &row);
		PvdaNoise noise       = {PVDA_NOISE_NORMAL, sizes.sigma};
		module                = pvda_backend_new_spqlios(sizes.nn);

		PvdaGlweSk* sk          = pvda_glwe_sk_new(&row);
		PvdaGlweSkPrep* sk_prep = pvda_glwe_sk_prep_new(module, &row);
		PvdaGgsw* ggsw          = pvda_ggsw_new(module, &params);
		PvdaZnx* m              = pvda_znx_new(sizes.nn);
		PvdaRnx* msg            = pvda_rnx_new(sizes.nn);
		pvda_glwe_sk_sample_ternary(bm_rng(), sk);
		pvda_glwe_sk_prepare(module, sk_prep, sk);
		for (uint64_t i = 0; i < sizes.nn; ++i) m->ptr[i] = i == 0;
		bit = pvda_ggsw_prep_new(module, &params);
		pvda_ggsw_encrypt(module, bm_rng(), ggsw, sk_prep, m, &noise);
		pvda_ggsw_prepare(module, bit, ggsw);
		for (uint64_t i = 0; i < n; ++i)
		{
			ct.push_back(pvda_glwe_new(module, &row));
			bm_rnx_random_vec(msg, &row);
			bm_glwe_encrypt_rnx(module, &ct[i]->v, sk_prep, msg, &noise);
			views.push_back(ct[i]->v);
		}
		res = pvda_glwe_new(module, &row);

		pvda_rnx_free(msg);
		pvda_znx_free(m);
		pvda_ggsw_free(ggsw);
		pvda_glwe_sk_prep_free(sk_prep);
		pvda_glwe_sk_free(sk);
	}

	~Inputs()
	{
		for (PvdaGlwe* c : ct) pvda_glwe_free(c);
		pvda_glwe_free(res);
		pvda_ggsw_prep_free(bit);
		pvda_backend_free(module);
	}
};

}  // namespace

void bench_hebits_cmux(benchmark::State& state)
{
	Inputs x(HEBITS_PARAMS[state.range(0)], 2);
	for (auto _ : state)
	{
		pvda_hebits_cmux(x.module, &x.res->v, &x.views[0], &x.views[1], x.bit, 0);
		benchmark::DoNotOptimize(x.res->v.ptr);
	}
}
BENCHMARK(bench_hebits_cmux)->DenseRange(0, 1);

/** @brief Selection among 64 ciphertexts. */
void bench_hebits_cmux_tree(benchmark::State& state)
{
	Inputs x(HEBITS_PARAMS[state.range(0)], 64);
	const PvdaGgswPrep* sel[6] = {x.bit, x.bit, x.bit, x.bit, x.bit, x.bit};
	for (auto _ : state)
	{
		pvda_hebits_cmux_tree(x.module, &x.res->v, x.views.data(), 64, sel, 6);
		benchmark::DoNotOptimize(x.res->v.ptr);
	}
}
BENCHMARK(bench_hebits_cmux_tree)->DenseRange(0, 1);
