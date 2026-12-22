#include "pvda/glwe/sk.h"

#include <stdlib.h>
#include <string.h>

#include "adapter/backend_internal.h"
#include "common/compat_internal.h"
#include "common/error_internal.h"
#include "common/log_internal.h"
#include "glwe/glwe_internal.h"
#include "pvda/common/status.h"
#include "pvda/poly/sample.h"

PvdaGlweSk* pvda_glwe_sk_new(const PvdaGlweParams* params)
{
	if (params->nn == 0 || params->k == 0 || params->k > SIZE_MAX / sizeof(int64_t) / params->nn) return NULL;
	PvdaGlweSk* sk = malloc(sizeof(PvdaGlweSk));
	if (!sk) return NULL;
	*sk = (PvdaGlweSk){.nn = params->nn, .k = params->k, .coefs = calloc(params->nn * params->k, sizeof(int64_t))};
	if (!sk->coefs)
	{
		free(sk);
		return NULL;
	}
	return sk;
}

void pvda_glwe_sk_free(PvdaGlweSk* sk)
{
	if (!sk) return;
	pvdai_mem_zero_secure(sk->coefs, sk->nn * sk->k * sizeof(int64_t));
	free(sk->coefs);
	free(sk);
}

static PvdaZnx all_coefs(const PvdaGlweSk* sk) { return (PvdaZnx){.nn = sk->nn * sk->k, .ptr = sk->coefs}; }

int pvda_glwe_sk_sample_uniform(PvdaRng* rng, PvdaGlweSk* sk, uint64_t nb_bits)
{
	PvdaZnx all = all_coefs(sk);
	return pvda_znx_sample_uniform_pow2(rng, &all, nb_bits);
}

int pvda_glwe_sk_sample_binary(PvdaRng* rng, PvdaGlweSk* sk)
{
	PvdaZnx all = all_coefs(sk);
	return pvda_znx_sample_binary(rng, &all);
}

int pvda_glwe_sk_sample_ternary(PvdaRng* rng, PvdaGlweSk* sk)
{
	PvdaZnx all = all_coefs(sk);
	return pvda_znx_sample_ternary(rng, &all);
}

PvdaZnx pvda_glwe_sk_get_poly(const PvdaGlweSk* sk, uint64_t j)
{
	if (j >= sk->k) return (PvdaZnx){0};
	return (PvdaZnx){.nn = sk->nn, .ptr = sk->coefs + j * sk->nn};
}

PvdaGlweSkPrep* pvda_glwe_sk_prep_new(const PvdaBackend* be, const PvdaGlweParams* params)
{
	if (params->nn != pvda_backend_get_nn(be))
	{
		pvdai_log_print_error(PVDA_STATUS_SIZE_MISMATCH,
		                      "pvda_glwe_sk_prep_new: params and backend ring dimensions differ");
		return NULL;
	}
	if (params->k == 0 || params->k > SIZE_MAX / sizeof(int64_t) / params->nn) return NULL;
	PvdaGlweSkPrep* sk = calloc(1, sizeof(PvdaGlweSkPrep));
	if (!sk) return NULL;
	sk->backend = be;
	sk->nn      = params->nn;
	sk->k       = params->k;
	sk->coefs   = calloc(sk->nn * sk->k, sizeof(int64_t));
	sk->prep    = calloc(sk->k, sizeof(PvdaZnxPrep*));
	int ok      = sk->coefs && sk->prep;
	for (uint64_t j = 0; ok && j < sk->k; ++j) ok = (sk->prep[j] = pvdai_znx_prep_new(be)) != NULL;
	if (ok) return sk;
	pvda_glwe_sk_prep_free(sk);
	return NULL;
}

void pvda_glwe_sk_prep_free(PvdaGlweSkPrep* sk)
{
	if (!sk) return;
	if (sk->prep)
		for (uint64_t j = 0; j < sk->k; ++j) pvdai_znx_prep_free_secure(sk->backend, sk->prep[j]);
	free((void*)sk->prep);
	if (sk->coefs) pvdai_mem_zero_secure(sk->coefs, sk->nn * sk->k * sizeof(int64_t));
	free(sk->coefs);
	free(sk);
}

int pvda_glwe_sk_prepare(const PvdaBackend* be, PvdaGlweSkPrep* res, const PvdaGlweSk* sk)
{
	PvdaStatus status = PVDA_STATUS_OK;
	PVDA_TRY(pvdai_glwe_check_backend(be, res->backend));
	if (res->nn != sk->nn || res->k != sk->k)
		PVDA_FAIL(PVDA_STATUS_SIZE_MISMATCH, "pvda_glwe_sk_prepare: keys have different nn or k");
	memcpy(res->coefs, sk->coefs, sk->nn * sk->k * sizeof(int64_t));
	for (uint64_t j = 0; j < sk->k; ++j)
	{
		PvdaZnx s_j = pvda_glwe_sk_get_poly(sk, j);
		PVDA_TRY(pvdai_znx_coef_to_prep(be, res->prep[j], &s_j));
	}
cleanup:
	return status;
}

const PvdaZnxPrep* pvda_glwe_sk_prep_get_poly(const PvdaGlweSkPrep* sk, uint64_t j)
{
	return j < sk->k ? sk->prep[j] : NULL;
}

PvdaZnx pvda_glwe_sk_prep_get_coef(const PvdaGlweSkPrep* sk, uint64_t j)
{
	if (j >= sk->k) return (PvdaZnx){0};
	return (PvdaZnx){.nn = sk->nn, .ptr = sk->coefs + j * sk->nn};
}
