#include <benchmark/benchmark.h>

extern "C" {
#include "adapter/backend_internal.h"
#include "ggsw_arithmetic.h"
#include "ggsw_ciphertext.h"
#include "ggsw_params.h"
#include "glwe_params.h"
#include "pvda/poly/biv.h"
#include "pvda/poly/sample.h"
#include "pvda/poly/univ.h"
}

#include "params.h"
#include "utils.hpp"
#define MSGBITS 12  //Bit size of m

void bench_unprepared_ggsw_ext_prod(benchmark::State& state)
{
	PvdaBackend* module = pvda_backend_new_spqlios(NBASE);
	GLWEParams* params_glwe =
	    new_glwe_params(NBASE, KBASE, KAPPABASE, NLIMBSBASE, SIGMABASE, NOISE_UNIFORM_POWER_OF_TWO);
	GGSWParams* params_ggsw = new_ggsw_params(params_glwe, KBASE, KAPPABASE, NLIMBSBASE);

	GLWESecretKey* sk              = new_glwe_secret_key(params_glwe);
	GLWESecretKeyPrepared* sk_prep = new_glwe_secret_key_prepared(module, params_glwe);
	PvdaZnx* m                     = pvda_znx_new(params_glwe->nn);
	GLWECiphertext* glwe_input     = new_glwe(params_glwe);
	GLWECiphertext* glwe_computed  = new_glwe(params_glwe);
	GGSWCiphertext* ggsw           = new_ggsw(params_ggsw);
	PvdaBiv* result_biv            = pvda_biv_new(module, glwe_params_l_a(params_glwe), params_glwe->kappa);
	PvdaRnx* result_univ           = pvda_rnx_new(params_glwe->nn);
	PvdaRnx* m_glwe                = pvda_rnx_new(params_glwe->nn);

	glwe_sk_random_uniform(module, sk, SKBITS);
	glwe_sk_prepare(module, sk_prep, sk);

	pvda_znx_sample_uniform_pow2(pvdai_backend_get_rng(module), m, MSGBITS);
	rnx_random_vec(module, m_glwe, params_glwe);
	ggsw_secret_encrypt(module, ggsw, sk_prep, m);
	glwe_secret_encrypt_rnx(module, glwe_input, sk_prep, m_glwe);

	for (auto _ : state)
	{
		ggsw_external_product_unprepared(module, glwe_computed, glwe_input, ggsw);
		benchmark::DoNotOptimize(glwe_computed);
	}

	delete_glwe_secret_key(sk);
	delete_glwe_secret_key_prepared(sk_prep);
	pvda_znx_free(m);
	delete_glwe(glwe_input);
	delete_glwe(glwe_computed);
	delete_ggsw(ggsw);
	pvda_biv_free(result_biv);
	pvda_rnx_free(result_univ);
	pvda_rnx_free(m_glwe);

	pvda_backend_free(module);
	delete_glwe_params(params_glwe);
	delete_ggsw_params(params_ggsw);
}

BENCHMARK(bench_unprepared_ggsw_ext_prod);

void bench_ggsw_prepared_prod(benchmark::State& state)
{
	double sigma = ldexp(1.0, 4 - (LBASE)*KAPPABASE);

	PvdaBackend* module     = pvda_backend_new_spqlios(NBASE);
	GLWEParams* params_glwe = new_glwe_params(NBASE, KBASE, KAPPABASE, NLIMBSBASE, sigma, NOISE_UNIFORM_POWER_OF_TWO);
	GGSWParams* params_ggsw = new_ggsw_params(params_glwe, KBASE, KAPPABASE, NLIMBSBASE);

	GLWESecretKey* sk              = new_glwe_secret_key(params_glwe);
	GLWESecretKeyPrepared* sk_prep = new_glwe_secret_key_prepared(module, params_glwe);
	PvdaZnx* m                     = pvda_znx_new(params_glwe->nn);
	GLWECiphertext* glwe_input     = new_glwe(params_glwe);
	GLWECiphertext* glwe_computed  = new_glwe(params_glwe);
	GGSWCiphertext* ggsw           = new_ggsw(params_ggsw);
	GGSWCiphertextPrep* ggsw_prep  = new_ggsw_prep(module, params_ggsw);
	PvdaBiv* result_biv            = pvda_biv_new(module, glwe_params_l_a(params_glwe), params_glwe->kappa);
	PvdaRnx* result_univ           = pvda_rnx_new(params_glwe->nn);
	PvdaRnx* m_glwe                = pvda_rnx_new(params_glwe->nn);

	glwe_sk_random_uniform(module, sk, 3);
	glwe_sk_prepare(module, sk_prep, sk);

	pvda_znx_sample_uniform_pow2(pvdai_backend_get_rng(module), m, 4);
	rnx_random_vec(module, m_glwe, params_glwe);
	ggsw_secret_encrypt(module, ggsw, sk_prep, m);
	ggsw_prepare(module, ggsw_prep, ggsw);
	glwe_secret_encrypt_rnx(module, glwe_input, sk_prep, m_glwe);

	for (auto _ : state)
	{
		ggsw_external_product(module, glwe_computed, glwe_input, ggsw_prep);
		benchmark::DoNotOptimize(glwe_computed);
	}

	delete_glwe_secret_key(sk);
	delete_glwe_secret_key_prepared(sk_prep);
	pvda_znx_free(m);
	delete_glwe(glwe_input);
	delete_glwe(glwe_computed);
	delete_ggsw(ggsw);
	delete_ggsw_prep(ggsw_prep);
	pvda_biv_free(result_biv);
	pvda_rnx_free(result_univ);
	pvda_rnx_free(m_glwe);

	pvda_backend_free(module);
	delete_glwe_params(params_glwe);
	delete_ggsw_params(params_ggsw);
}

BENCHMARK(bench_ggsw_prepared_prod);

void bench_ggsw_prepare(benchmark::State& state)
{
	double sigma = ldexp(1.0, 4 - (LBASE)*KAPPABASE);

	PvdaBackend* module     = pvda_backend_new_spqlios(NBASE);
	GLWEParams* params_glwe = new_glwe_params(NBASE, KBASE, KAPPABASE, NLIMBSBASE, sigma, NOISE_UNIFORM_POWER_OF_TWO);
	GGSWParams* params_ggsw = new_ggsw_params(params_glwe, KBASE, KAPPABASE, NLIMBSBASE);

	GLWESecretKey* sk              = new_glwe_secret_key(params_glwe);
	GLWESecretKeyPrepared* sk_prep = new_glwe_secret_key_prepared(module, params_glwe);
	PvdaZnx* m                     = pvda_znx_new(params_glwe->nn);
	GGSWCiphertext* ggsw           = new_ggsw(params_ggsw);
	GGSWCiphertextPrep* ggsw_prep  = new_ggsw_prep(module, params_ggsw);
	PvdaBiv* result_biv            = pvda_biv_new(module, glwe_params_l_a(params_glwe), params_glwe->kappa);
	PvdaRnx* result_univ           = pvda_rnx_new(params_glwe->nn);

	glwe_sk_random_uniform(module, sk, 3);
	glwe_sk_prepare(module, sk_prep, sk);

	pvda_znx_sample_uniform_pow2(pvdai_backend_get_rng(module), m, 4);
	ggsw_secret_encrypt(module, ggsw, sk_prep, m);

	for (auto _ : state)
	{
		ggsw_prepare(module, ggsw_prep, ggsw);
		benchmark::DoNotOptimize(ggsw_prep);
	}

	delete_glwe_secret_key(sk);
	delete_glwe_secret_key_prepared(sk_prep);
	pvda_znx_free(m);
	delete_ggsw(ggsw);
	delete_ggsw_prep(ggsw_prep);
	pvda_biv_free(result_biv);
	pvda_rnx_free(result_univ);

	pvda_backend_free(module);
	delete_glwe_params(params_glwe);
	delete_ggsw_params(params_ggsw);
}

BENCHMARK(bench_ggsw_prepare);
