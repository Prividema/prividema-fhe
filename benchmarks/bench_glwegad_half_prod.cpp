#include <benchmark/benchmark.h>

#include <cmath>

extern "C" {
#include "adapter/backend_internal.h"
#include "ggsw_arithmetic.h"
#include "ggsw_params.h"
#include "glwe_key.h"
#include "glwe_params.h"
#include "glwegadget_arithmetic.h"
#include "glwegadget_ciphertext.h"
#include "pvda/poly/biv.h"
#include "pvda/poly/sample.h"
#include "pvda/poly/univ.h"
}

#include "params.h"
#define MBITS 12  //Bit size of m
#define UBITS 6   //Bit size of u

void bench_glwegad_half_prod(benchmark::State& state)
{
	PvdaBackend* module = pvda_backend_new_spqlios(NBASE);
	GLWEParams* params_glwe =
	    new_glwe_params(NBASE, KBASE, KAPPABASE, NLIMBSBASE, SIGMABASE, NOISE_UNIFORM_POWER_OF_TWO);
	GGSWParams* params_ggsw             = new_ggsw_params(params_glwe, KBASE, KAPPABASE, NLIMBSBASE);
	GLWEGadgetParams* params_glwegadget = new_glwegadget_params(params_glwe, KAPPABASE, LBASE);

	GLWESecretKey* sk                      = new_glwe_secret_key(params_glwe);
	GLWESecretKeyPrepared* sk_prep         = new_glwe_secret_key_prepared(module, params_glwe);
	GLWECiphertext* glwe                   = new_glwe(params_glwe);
	GLWEGadgetCiphertext* glwegadget_ct    = new_glwegadget(params_glwegadget);
	GLWEGadgetCiphertextPrep* glwegad_prep = new_glwegadget_prep(module, params_glwegadget);
	PvdaZnx* u_univ                        = pvda_znx_new(params_glwe->nn);
	PvdaTnx* m_univ_tnx                    = pvda_tnx_new(params_glwe->nn);
	PvdaBiv* m                             = pvda_biv_new(module, glwe_params_l_a(params_glwe), params_glwe->kappa);

	glwe_sk_random_uniform(module, sk, SKBITS);
	glwe_sk_prepare(module, sk_prep, sk);
	pvda_znx_sample_uniform_pow2(pvdai_backend_get_rng(module), u_univ, UBITS);
	PvdaZnx m_univ_tnx_znx = {m_univ_tnx->nn, (int64_t*)m_univ_tnx->ptr};
	pvda_znx_sample_uniform_pow2(pvdai_backend_get_rng(module), &m_univ_tnx_znx, MBITS);
	pvda_tnx_to_biv(module, &m->v, m_univ_tnx, 0);

	glwegadget_secret_encrypt(module, glwegadget_ct, sk_prep, u_univ);
	glwegadget_prepare(module, glwegad_prep, glwegadget_ct);

	for (auto _ : state)
	{
		glwegadget_half_prod(module, glwe, glwegad_prep, &m->v);
		benchmark::DoNotOptimize(glwe);
	}

	pvda_biv_free(m);
	pvda_znx_free(u_univ);
	pvda_tnx_free(m_univ_tnx);

	delete_glwegadget(glwegadget_ct);
	delete_glwegadget_prep(glwegad_prep);
	delete_glwe(glwe);

	delete_glwe_params(params_glwe);
	delete_ggsw_params(params_ggsw);
	delete_glwegadget_params(params_glwegadget);
	delete_glwe_secret_key(sk);
	delete_glwe_secret_key_prepared(sk_prep);
	pvda_backend_free(module);
}

BENCHMARK(bench_glwegad_half_prod);

void bench_glwegad_half_prod_dft(benchmark::State& state)
{
	PvdaBackend* module = pvda_backend_new_spqlios(NBASE);
	GLWEParams* params_glwe =
	    new_glwe_params(NBASE, KBASE, KAPPABASE, NLIMBSBASE, SIGMABASE, NOISE_UNIFORM_POWER_OF_TWO);
	GGSWParams* params_ggsw             = new_ggsw_params(params_glwe, KBASE, KAPPABASE, NLIMBSBASE);
	GLWEGadgetParams* params_glwegadget = new_glwegadget_params(params_glwe, KAPPABASE, LBASE);

	GLWESecretKey* sk                      = new_glwe_secret_key(params_glwe);
	GLWESecretKeyPrepared* sk_prep         = new_glwe_secret_key_prepared(module, params_glwe);
	GLWECiphertext* glwe                   = new_glwe(params_glwe);
	GLWECiphertextDFT* glwe_dft            = new_glwe_dft(module, params_glwe);
	GLWEGadgetCiphertext* glwegadget_ct    = new_glwegadget(params_glwegadget);
	GLWEGadgetCiphertextPrep* glwegad_prep = new_glwegadget_prep(module, params_glwegadget);
	PvdaZnx* u_univ                        = pvda_znx_new(params_glwe->nn);
	PvdaTnx* m_univ_tnx                    = pvda_tnx_new(params_glwe->nn);
	PvdaBiv* m                             = pvda_biv_new(module, glwe_params_l_a(params_glwe), params_glwe->kappa);
	PvdaBivDft* m_dft                      = pvda_biv_dft_new(module, glwe_params_l_a(params_glwe));

	glwe_sk_random_uniform(module, sk, SKBITS);
	glwe_sk_prepare(module, sk_prep, sk);
	pvda_znx_sample_uniform_pow2(pvdai_backend_get_rng(module), u_univ, UBITS);
	PvdaZnx m_univ_tnx_znx = {m_univ_tnx->nn, (int64_t*)m_univ_tnx->ptr};
	pvda_znx_sample_uniform_pow2(pvdai_backend_get_rng(module), &m_univ_tnx_znx, MBITS);
	pvda_tnx_to_biv(module, &m->v, m_univ_tnx, 0);
	pvda_biv_coef_to_dft(module, m_dft, &m->v, glwe_params_l_a(params_glwe));

	glwegadget_secret_encrypt(module, glwegadget_ct, sk_prep, u_univ);
	glwegadget_prepare(module, glwegad_prep, glwegadget_ct);

	for (auto _ : state)
	{
		glwegadget_half_prod_dft_to_dft(module, glwe_dft, glwegad_prep, m_dft);
		benchmark::DoNotOptimize(glwe);
	}

	pvda_biv_free(m);
	pvda_biv_dft_free(module, m_dft);
	pvda_znx_free(u_univ);
	pvda_tnx_free(m_univ_tnx);

	delete_glwegadget(glwegadget_ct);
	delete_glwegadget_prep(glwegad_prep);
	delete_glwe(glwe);
	delete_glwe_dft(glwe_dft);

	delete_glwe_params(params_glwe);
	delete_ggsw_params(params_ggsw);
	delete_glwegadget_params(params_glwegadget);
	delete_glwe_secret_key(sk);
	delete_glwe_secret_key_prepared(sk_prep);
	pvda_backend_free(module);
}

BENCHMARK(bench_glwegad_half_prod_dft);

void bench_glwegad_half_prod_prep(benchmark::State& state)
{
	PvdaBackend* module = pvda_backend_new_spqlios(NBASE);
	GLWEParams* params_glwe =
	    new_glwe_params(NBASE, KBASE, KAPPABASE, NLIMBSBASE, SIGMABASE, NOISE_UNIFORM_POWER_OF_TWO);
	GGSWParams* params_ggsw             = new_ggsw_params(params_glwe, KBASE, KAPPABASE, NLIMBSBASE);
	GLWEGadgetParams* params_glwegadget = new_glwegadget_params(params_glwe, KAPPABASE, LBASE);

	GLWESecretKey* sk                      = new_glwe_secret_key(params_glwe);
	GLWESecretKeyPrepared* sk_prep         = new_glwe_secret_key_prepared(module, params_glwe);
	GLWECiphertext* glwe                   = new_glwe(params_glwe);
	GLWECiphertextDFT* glwe_dft            = new_glwe_dft(module, params_glwe);
	GLWEGadgetCiphertext* glwegadget_ct    = new_glwegadget(params_glwegadget);
	GLWEGadgetCiphertextPrep* glwegad_prep = new_glwegadget_prep(module, params_glwegadget);
	PvdaZnx* u_univ                        = pvda_znx_new(params_glwe->nn);
	PvdaTnx* m_univ_tnx                    = pvda_tnx_new(params_glwe->nn);
	PvdaBiv* m                             = pvda_biv_new(module, glwe_params_l_a(params_glwe), params_glwe->kappa);
	PvdaBivPrep* m_prep                    = pvda_biv_prep_new(module, glwe_params_l_a(params_glwe));

	glwe_sk_random_uniform(module, sk, SKBITS);
	glwe_sk_prepare(module, sk_prep, sk);
	pvda_znx_sample_uniform_pow2(pvdai_backend_get_rng(module), u_univ, UBITS);
	PvdaZnx m_univ_tnx_znx = {m_univ_tnx->nn, (int64_t*)m_univ_tnx->ptr};
	pvda_znx_sample_uniform_pow2(pvdai_backend_get_rng(module), &m_univ_tnx_znx, MBITS);
	pvda_tnx_to_biv(module, &m->v, m_univ_tnx, 0);
	pvda_biv_coef_to_prep(module, m_prep, &m->v, glwe_params_l_a(params_glwe));

	glwegadget_secret_encrypt(module, glwegadget_ct, sk_prep, u_univ);
	glwegadget_prepare(module, glwegad_prep, glwegadget_ct);

	for (auto _ : state)
	{
		glwegadget_half_prod_prepared_to_dft(module, glwe_dft, glwegad_prep, m_prep);
		benchmark::DoNotOptimize(glwe);
	}

	pvda_biv_free(m);
	pvda_biv_prep_free(module, m_prep);
	pvda_znx_free(u_univ);
	pvda_tnx_free(m_univ_tnx);

	delete_glwegadget(glwegadget_ct);
	delete_glwegadget_prep(glwegad_prep);
	delete_glwe(glwe);
	delete_glwe_dft(glwe_dft);

	delete_glwe_params(params_glwe);
	delete_ggsw_params(params_ggsw);
	delete_glwegadget_params(params_glwegadget);
	delete_glwe_secret_key(sk);
	delete_glwe_secret_key_prepared(sk_prep);
	pvda_backend_free(module);
}

BENCHMARK(bench_glwegad_half_prod_prep);
