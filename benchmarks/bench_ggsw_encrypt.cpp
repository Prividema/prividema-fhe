#include <benchmark/benchmark.h>

extern "C" {
#include "adapter/backend_internal.h"
#include "ggsw_arithmetic.h"
#include "ggsw_ciphertext.h"
#include "ggsw_params.h"
#include "glwe_key.h"
#include "glwe_params.h"
#include "pvda/poly/biv.h"
#include "pvda/poly/sample.h"
#include "pvda/poly/univ.h"
}

#include "params.h"
#define MSGBITS 4  //Bit size of the message coefficients

void bench_ggsw_encrypt(benchmark::State& state)
{
	PvdaBackend* module = pvda_backend_new_spqlios(NBASE);
	GLWEParams* params_glwe =
	    new_glwe_params(NBASE, KBASE, KAPPABASE, NLIMBSBASE, SIGMABASE, NOISE_UNIFORM_POWER_OF_TWO);
	GGSWParams* params_ggsw = new_ggsw_params(params_glwe, KBASE, KAPPABASE, NLIMBSBASE);

	GLWESecretKey* sk              = new_glwe_secret_key(params_glwe);
	GLWESecretKeyPrepared* sk_prep = new_glwe_secret_key_prepared(module, params_glwe);
	PvdaZnx* m                     = pvda_znx_new(params_glwe->nn);
	GGSWCiphertext* ggsw_computed  = new_ggsw(params_ggsw);
	PvdaBiv* result_biv            = pvda_biv_new(module, glwe_params_l_a(params_glwe), params_glwe->kappa);
	PvdaRnx* result_univ           = pvda_rnx_new(params_glwe->nn);

	glwe_sk_random_uniform(module, sk, SKBITS);
	glwe_sk_prepare(module, sk_prep, sk);

	pvda_znx_sample_uniform_pow2(pvdai_backend_get_rng(module), m, MSGBITS);

	for (auto _ : state)
	{
		ggsw_secret_encrypt(module, ggsw_computed, sk_prep, m);
		benchmark::DoNotOptimize(ggsw_computed);
	}

	pvda_znx_free(m);
	delete_glwe_params(params_glwe);
	delete_ggsw_params(params_ggsw);
	delete_glwe_secret_key(sk);
	delete_glwe_secret_key_prepared(sk_prep);
	pvda_biv_free(result_biv);
	pvda_rnx_free(result_univ);
	delete_ggsw(ggsw_computed);
	pvda_backend_free(module);
}

BENCHMARK(bench_ggsw_encrypt);
