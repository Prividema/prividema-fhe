
#include <benchmark/benchmark.h>

#include <cmath>

extern "C" {
#include "adapter/backend_internal.h"
#include "ggsw_arithmetic.h"
#include "ggsw_params.h"
#include "glwe_arithmetic.h"
#include "glwe_key.h"
#include "glwe_params.h"
#include "glwegadget_arithmetic.h"
#include "pvda/poly/biv.h"
#include "pvda/poly/sample.h"
#include "pvda/poly/univ.h"
}

#include "params.h"

void bench_glwegad_auto(benchmark::State& state)
{
	PvdaBackend* module = pvda_backend_new_spqlios(NBASE);
	GLWEParams* params_glwe =
	    new_glwe_params(NBASE, KBASE, KAPPABASE, NLIMBSBASE, SIGMABASE, NOISE_UNIFORM_POWER_OF_TWO);
	GGSWParams* params_ggsw             = new_ggsw_params(params_glwe, KBASE, KAPPABASE, NLIMBSBASE);
	GLWEGadgetParams* params_glwegadget = new_glwegadget_params(params_glwe, KAPPABASE, LBASE);

	GLWESecretKey* sk                     = new_glwe_secret_key(params_glwe);
	GLWESecretKeyPrepared* sk_prep        = new_glwe_secret_key_prepared(module, params_glwe);
	GLWEAutomorphismKey* automorphism_key = new_automorphism_key(module, params_glwegadget);

	PvdaTnx* m_univ_tnx       = pvda_tnx_new(params_glwe->nn);
	PvdaTnx* m_expected_tnx   = pvda_tnx_new(params_glwe->nn);
	PvdaTnx* m_observed_tnx   = pvda_tnx_new(params_glwe->nn);
	PvdaBiv* m_auto           = pvda_biv_new(module, glwe_params_l_a(params_glwe), params_glwe->kappa);
	GLWECiphertext* glwe_ct   = new_glwe(params_glwe);
	GLWECiphertext* glwe_res  = new_glwe(params_glwe);
	GLWECiphertext* glwe_norm = new_glwe(params_glwe);

	glwe_sk_random_uniform(module, sk, 3);
	glwe_sk_prepare(module, sk_prep, sk);

	pvda_tnx_sample_uniform(pvdai_backend_get_rng(module), m_univ_tnx);
	glwe_secret_encrypt_tnx(module, glwe_ct, sk_prep, m_univ_tnx);

	int auto_p = 7;

	glwe_automorphism_key_generate(module, automorphism_key, sk_prep, auto_p);

	for (auto _ : state)
	{
		glwegadget_automorphism(module, glwe_res, automorphism_key, glwe_ct);
		benchmark::DoNotOptimize(glwe_res);
	}

	delete_glwe_secret_key(sk);
	delete_glwe_secret_key_prepared(sk_prep);
	delete_automorphism_key(automorphism_key);

	pvda_tnx_free(m_univ_tnx);
	pvda_tnx_free(m_observed_tnx);
	pvda_tnx_free(m_expected_tnx);
	delete_glwe(glwe_ct);
	delete_glwe(glwe_norm);
	delete_glwe(glwe_res);

	pvda_biv_free(m_auto);

	pvda_backend_free(module);
	delete_glwe_params(params_glwe);
	delete_ggsw_params(params_ggsw);
	delete_glwegadget_params(params_glwegadget);
}

BENCHMARK(bench_glwegad_auto);

void bench_glwegad_auto_norm(benchmark::State& state)
{
	PvdaBackend* module = pvda_backend_new_spqlios(NBASE);
	GLWEParams* params_glwe =
	    new_glwe_params(NBASE, KBASE, KAPPABASE, NLIMBSBASE, SIGMABASE, NOISE_UNIFORM_POWER_OF_TWO);
	GGSWParams* params_ggsw             = new_ggsw_params(params_glwe, KBASE, KAPPABASE, NLIMBSBASE);
	GLWEGadgetParams* params_glwegadget = new_glwegadget_params(params_glwe, KAPPABASE, LBASE);

	GLWESecretKey* sk                     = new_glwe_secret_key(params_glwe);
	GLWESecretKeyPrepared* sk_prep        = new_glwe_secret_key_prepared(module, params_glwe);
	GLWEAutomorphismKey* automorphism_key = new_automorphism_key(module, params_glwegadget);

	PvdaTnx* m_univ_tnx       = pvda_tnx_new(params_glwe->nn);
	PvdaTnx* m_expected_tnx   = pvda_tnx_new(params_glwe->nn);
	PvdaTnx* m_observed_tnx   = pvda_tnx_new(params_glwe->nn);
	PvdaBiv* m_auto           = pvda_biv_new(module, glwe_params_l_a(params_glwe), params_glwe->kappa);
	GLWECiphertext* glwe_ct   = new_glwe(params_glwe);
	GLWECiphertext* glwe_res  = new_glwe(params_glwe);
	GLWECiphertext* glwe_norm = new_glwe(params_glwe);

	glwe_sk_random_uniform(module, sk, 3);
	glwe_sk_prepare(module, sk_prep, sk);

	pvda_tnx_sample_uniform(pvdai_backend_get_rng(module), m_univ_tnx);
	glwe_secret_encrypt_tnx(module, glwe_ct, sk_prep, m_univ_tnx);

	int auto_p = 7;

	glwe_automorphism_key_generate(module, automorphism_key, sk_prep, auto_p);

	for (auto _ : state)
	{
		glwegadget_automorphism(module, glwe_res, automorphism_key, glwe_ct);
		glwe_normalize(module, glwe_ct, glwe_ct);
		benchmark::DoNotOptimize(glwe_res);
	}

	delete_glwe_secret_key(sk);
	delete_glwe_secret_key_prepared(sk_prep);
	delete_automorphism_key(automorphism_key);

	pvda_tnx_free(m_univ_tnx);
	pvda_tnx_free(m_observed_tnx);
	pvda_tnx_free(m_expected_tnx);
	delete_glwe(glwe_ct);
	delete_glwe(glwe_norm);
	delete_glwe(glwe_res);

	pvda_biv_free(m_auto);

	pvda_backend_free(module);
	delete_glwe_params(params_glwe);
	delete_ggsw_params(params_ggsw);
	delete_glwegadget_params(params_glwegadget);
}

BENCHMARK(bench_glwegad_auto_norm);
