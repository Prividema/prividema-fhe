#include "glwe_key.h"

#include <assert.h>
#include <stdint.h>
#include <stdlib.h>
#include <string.h>

#include "adapter/backend_internal.h"
#include "common/error_internal.h"
#include "glwe_params.h"
#include "pvda/adapter/backend.h"
#include "pvda/poly/sample.h"

// =============================================
// |                                           |
// |                Secret Key                 |
// |                                           |
// =============================================

GLWESecretKey* new_glwe_secret_key(GLWEParams* params_glwe)
{
	GLWESecretKey* sk = malloc(sizeof(GLWESecretKey));
	CHECK_ALLOC(sk, "sk's malloc failed in new_glwe_secret_key");

	sk->nn = params_glwe->nn;
	sk->k  = params_glwe->k;

	sk->values = calloc(params_glwe->nn * params_glwe->k, sizeof(int64_t));
	sk->polys  = malloc(params_glwe->k * sizeof(PvdaZnx));
	CHECK_ALLOC(sk->values, "values creation failed in glwe key generation");
	CHECK_ALLOC(sk->polys, "polys creation failed in glwe key generation");
	for (uint64_t j = 0; j < sk->k; ++j) sk->polys[j] = (PvdaZnx){.nn = sk->nn, .ptr = sk->values + j * sk->nn};

	return sk;

cleanup:
	delete_glwe_secret_key(sk);
	return NULL;
}

void delete_glwe_secret_key(GLWESecretKey* sk)
{
	if (!sk) return;
	free(sk->values);
	free(sk->polys);
	free(sk);
}

int glwe_sk_random_uniform(const PvdaBackend* module, GLWESecretKey* sk, uint64_t nb_bits)
{
	PvdaZnx all = {.nn = sk->nn * sk->k, .ptr = sk->values};
	// The Secret key values
	// Uniform random generation of k Zn[X] polynomials.
	CHECK_CALL(pvda_znx_sample_uniform_pow2(pvdai_backend_get_rng(module), &all, nb_bits),
	           "random vector generation failed in key generation");

	return 0;

cleanup:
	return -1;
}

int glwe_sk_random_binary(const PvdaBackend* module, GLWESecretKey* sk)
{
	PvdaZnx all = {.nn = sk->nn * sk->k, .ptr = sk->values};
	// The Secret key values
	// Uniform random generation of k Zn[X] polynomials.
	CHECK_CALL(pvda_znx_sample_binary(pvdai_backend_get_rng(module), &all),
	           "random vector generation failed in key generation");

	return 0;

cleanup:
	return -1;
}

int glwe_sk_random_ternary(const PvdaBackend* module, GLWESecretKey* sk)
{
	PvdaZnx all = {.nn = sk->nn * sk->k, .ptr = sk->values};
	// The Secret key values
	// Uniform random generation of k Zn[X] polynomials.
	CHECK_CALL(pvda_znx_sample_ternary(pvdai_backend_get_rng(module), &all),
	           "random vector generation failed in key generation");

	return 0;

cleanup:
	return -1;
}

PvdaZnx* glwe_sk_extract_poly(GLWESecretKey* sk, uint64_t pos)
{
	assert(pos < sk->k);
	return &sk->polys[pos];
}

// =============================================
// |                                           |
// |           Secret Key Prepared             |
// |                                           |
// =============================================

GLWESecretKeyPrepared* new_glwe_secret_key_prepared(const PvdaBackend* module, GLWEParams* params_glwe)
{
	GLWESecretKeyPrepared* sk = calloc(1, sizeof(GLWESecretKeyPrepared));
	CHECK_ALLOC(sk, "sk's allocation failed in new_glwe_secret_key_prepared");

	// Set before any other allocation: delete_glwe_secret_key_prepared needs it to free the components
	sk->module = module;
	sk->nn     = params_glwe->nn;
	sk->k      = params_glwe->k;

	// Coefficient-space copy of the key
	sk->values_coef = malloc(sk->nn * sk->k * sizeof(int64_t));
	sk->polys_coef  = malloc(sk->k * sizeof(PvdaZnx));
	CHECK_ALLOC(sk->values_coef, "values_coef's allocation failed in new_glwe_secret_key_prepared");
	CHECK_ALLOC(sk->polys_coef, "polys_coef's allocation failed in new_glwe_secret_key_prepared");
	for (uint64_t j = 0; j < sk->k; ++j)
		sk->polys_coef[j] = (PvdaZnx){.nn = sk->nn, .ptr = sk->values_coef + j * sk->nn};

	// Array of k handles, zeroed so that a partial failure leaves NULLs that the delete function can skip
	sk->values_prep = calloc(sk->k, sizeof(PvdaZnxPrep*));
	CHECK_ALLOC(sk->values_prep, "values_prep's allocation failed in new_glwe_secret_key_prepared");

	// One backend object per key component
	for (uint64_t j = 0; j < sk->k; ++j)
	{
		sk->values_prep[j] = pvdai_znx_prep_new(module);
		CHECK_ALLOC(sk->values_prep[j], "prepared key component allocation failed in new_glwe_secret_key_prepared");
	}

	return sk;

cleanup:
	delete_glwe_secret_key_prepared(sk);
	return NULL;
}

void delete_glwe_secret_key_prepared(GLWESecretKeyPrepared* sk_prep)
{
	if (!sk_prep) return;

	if (sk_prep->values_prep)
		for (uint64_t j = 0; j < sk_prep->k; ++j) pvdai_znx_prep_free(sk_prep->module, sk_prep->values_prep[j]);

	free((void*)sk_prep->values_prep);
	free(sk_prep->values_coef);
	free(sk_prep->polys_coef);
	free(sk_prep);
}

PvdaZnxPrep* glwe_prepared_sk_extract_poly_prep(const GLWESecretKeyPrepared* sk_prep, uint64_t pos)
{
	assert(pos < sk_prep->k);
	return sk_prep->values_prep[pos];
}

const PvdaZnx* glwe_sk_prepared_extract_poly_coefs(const GLWESecretKeyPrepared* sk_prep, uint64_t pos)
{
	assert(pos < sk_prep->k);
	return &sk_prep->polys_coef[pos];
}

// =============================================
// |                                           |
// |           Secret Key Transforms           |
// |                                           |
// =============================================

int glwe_sk_prepare(const PvdaBackend* module, GLWESecretKeyPrepared* sk_prep, const GLWESecretKey* sk)
{
	int status  = -1;
	uint64_t nn = sk->nn;

	// The prepared key must have been allocated for the same key shape and with the same backend
	assert(sk_prep->nn == sk->nn && sk_prep->k == sk->k);
	assert(sk_prep->module == module);

	// Coefficient-space copy
	memcpy(sk_prep->values_coef, sk->values, nn * sk->k * sizeof(int64_t));

	// Each component is prepared as the scalar operand of scalar-vector products
	for (uint64_t j = 0; j < sk->k; ++j)
	{
		CHECK_CALL(pvdai_znx_coef_to_prep(module, sk_prep->values_prep[j], &sk->polys[j]),
		           "SVP preparation of a secret key component failed in glwe_sk_prepare");
	}

	status = 0;

cleanup:
	return status;
}
