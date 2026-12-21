#include <benchmark/benchmark.h>

extern "C" {
#include "glwe_ciphertext.h"
#include "glwe_key.h"
#include "glwe_params.h"
#include "pvda/poly/biv.h"
#include "pvda/poly/sample.h"
#include "pvda/poly/univ.h"
}

#include "params.h"
#include "utils.hpp"

void bench_enc_dec_rnx(benchmark::State& state)
{
	PvdaBackend* module = pvda_backend_new_spqlios(NBASE);
	GLWEParams* params_glwe =
	    new_glwe_params(NBASE, KBASE, KAPPABASE, NLIMBSBASE, SIGMABASE, NOISE_UNIFORM_POWER_OF_TWO);

	GLWESecretKey* sk              = new_glwe_secret_key(params_glwe);
	GLWESecretKeyPrepared* sk_prep = new_glwe_secret_key_prepared(module, params_glwe);
	PvdaRnx* m                     = pvda_rnx_new(params_glwe->nn);
	GLWECiphertext* glwe_computed  = new_glwe(params_glwe);
	PvdaBiv* result_biv            = pvda_biv_new(module, glwe_params_l_a(params_glwe), params_glwe->kappa);
	PvdaRnx* result_univ           = pvda_rnx_new(params_glwe->nn);

	glwe_sk_random_uniform(module, sk, SKBITS);
	glwe_sk_prepare(module, sk_prep, sk);

	rnx_random_vec(module, m, params_glwe);

	for (auto _ : state)
	{
		glwe_secret_encrypt_rnx(module, glwe_computed, sk_prep, m);
		glwe_secret_decrypt(module, &result_biv->v, sk_prep, glwe_computed);
		pvda_biv_to_rnx(module, result_univ, &result_biv->v, 0);
		benchmark::DoNotOptimize(result_univ);
	}

	pvda_rnx_free(m);
	delete_glwe(glwe_computed);
	delete_glwe_params(params_glwe);
	delete_glwe_secret_key(sk);
	delete_glwe_secret_key_prepared(sk_prep);
	pvda_biv_free(result_biv);
	pvda_rnx_free(result_univ);
	pvda_backend_free(module);
}

BENCHMARK(bench_enc_dec_rnx);
