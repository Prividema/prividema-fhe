#include <benchmark/benchmark.h>

extern "C" {
#include "adapter/backend_internal.h"
#include "glwe_ciphertext.h"
#include "glwe_key.h"
#include "glwe_params.h"
#include "pvda/poly/biv.h"
#include "pvda/poly/sample.h"
#include "pvda/poly/univ.h"
}

#include "params.h"
#include "utils.hpp"

void bench_encrypt_rnx(benchmark::State& state)
{
	PvdaBackend* module = pvda_backend_new_spqlios(NBASE);
	GLWEParams* params_glwe =
	    new_glwe_params(NBASE, KBASE, KAPPABASE, NLIMBSBASE, SIGMABASE, NOISE_UNIFORM_POWER_OF_TWO);

	GLWESecretKey* sk              = new_glwe_secret_key(params_glwe);
	GLWESecretKeyPrepared* sk_prep = new_glwe_secret_key_prepared(module, params_glwe);
	PvdaRnx* m                     = pvda_rnx_new(params_glwe->nn);
	GLWECiphertext* glwe_computed  = new_glwe(params_glwe);

	glwe_sk_random_uniform(module, sk, SKBITS);
	glwe_sk_prepare(module, sk_prep, sk);

	rnx_random_vec(module, m, params_glwe);

	for (auto _ : state)
	{
		glwe_secret_encrypt_rnx(module, glwe_computed, sk_prep, m);
		benchmark::DoNotOptimize(glwe_computed);
	}

	pvda_rnx_free(m);
	delete_glwe(glwe_computed);
	delete_glwe_params(params_glwe);
	delete_glwe_secret_key(sk);
	delete_glwe_secret_key_prepared(sk_prep);
	pvda_backend_free(module);
}

BENCHMARK(bench_encrypt_rnx);

void bench_encrypt_tnx(benchmark::State& state)
{
	PvdaBackend* module = pvda_backend_new_spqlios(NBASE);
	GLWEParams* params_glwe =
	    new_glwe_params(NBASE, KBASE, KAPPABASE, NLIMBSBASE, SIGMABASE, NOISE_UNIFORM_POWER_OF_TWO);

	GLWESecretKey* sk              = new_glwe_secret_key(params_glwe);
	GLWESecretKeyPrepared* sk_prep = new_glwe_secret_key_prepared(module, params_glwe);
	PvdaTnx* m                     = pvda_tnx_new(params_glwe->nn);
	GLWECiphertext* glwe_computed  = new_glwe(params_glwe);

	glwe_sk_random_uniform(module, sk, SKBITS);
	glwe_sk_prepare(module, sk_prep, sk);

	pvda_tnx_sample_uniform(pvdai_backend_get_rng(module), m);

	for (auto _ : state)
	{
		glwe_secret_encrypt_tnx(module, glwe_computed, sk_prep, m);
		benchmark::DoNotOptimize(glwe_computed);
	}

	pvda_tnx_free(m);
	delete_glwe(glwe_computed);
	delete_glwe_params(params_glwe);
	delete_glwe_secret_key(sk);
	delete_glwe_secret_key_prepared(sk_prep);
	pvda_backend_free(module);
}

BENCHMARK(bench_encrypt_tnx);

void bench_encrypt_tnx_normalnoise(benchmark::State& state)
{
	PvdaBackend* module     = pvda_backend_new_spqlios(NBASE);
	GLWEParams* params_glwe = new_glwe_params(NBASE, KBASE, KAPPABASE, NLIMBSBASE, SIGMABASE, NOISE_NORMAL);

	GLWESecretKey* sk              = new_glwe_secret_key(params_glwe);
	GLWESecretKeyPrepared* sk_prep = new_glwe_secret_key_prepared(module, params_glwe);
	PvdaTnx* m                     = pvda_tnx_new(params_glwe->nn);
	GLWECiphertext* glwe_computed  = new_glwe(params_glwe);

	glwe_sk_random_uniform(module, sk, SKBITS);
	glwe_sk_prepare(module, sk_prep, sk);

	pvda_tnx_sample_uniform(pvdai_backend_get_rng(module), m);

	for (auto _ : state)
	{
		glwe_secret_encrypt_tnx(module, glwe_computed, sk_prep, m);
		benchmark::DoNotOptimize(glwe_computed);
	}

	pvda_tnx_free(m);
	delete_glwe(glwe_computed);
	delete_glwe_params(params_glwe);
	delete_glwe_secret_key(sk);
	delete_glwe_secret_key_prepared(sk_prep);
	pvda_backend_free(module);
}

// Benchmark omitted until normal noise implementation
//BENCHMARK(bench_encrypt_tnx_normalnoise);
