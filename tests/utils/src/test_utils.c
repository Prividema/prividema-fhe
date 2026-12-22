
#include "test_utils.h"

#include <inttypes.h>
#include <math.h>
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#include "common/error_internal.h"
#include "common/math_internal.h"
#include "pvda/adapter/rng.h"
#include "pvda/glwe/params.h"
#include "pvda/poly/biv.h"
#include "pvda/poly/sample.h"
#include "pvda/poly/univ.h"
#include "pvda_test.h"
#include "remote_backend.h"

/** @brief 1 if the environment variable PVDA_TEST_BACKEND is remote, 0 if it is spqlios or not set. */
static int is_backend_remote(void)
{
	const char* name = getenv("PVDA_TEST_BACKEND");
	if (!name || strcmp(name, "spqlios") == 0) return 0;
	if (strcmp(name, "remote") == 0) return 1;
	fprintf(stderr, "PVDA_TEST_BACKEND must be spqlios or remote, not %s\n", name);
	exit(2);
}

double generate_sigma(PvdaTstParams* p)
{
	if (p->sigma > 0.0) return p->sigma;
	if (p->sigma < 0.0) return ldexp(1.0, (int)p->sigma);

	// If p == 0 default sigma which has arbitrarily chosen to be 4 bits of the last limb: 2^(4-K*l_a)
	int64_t l_a = ((p->nb_limbs + 1) / (p->k + 1));
	return ldexp(1.0, 4 - l_a * p->kappa);
}

void pvda_assert_polynomial_distance(const PvdaGlweParams* params_glwe, PvdaRnx* a, PvdaRnx* b, double max_err,
                                     double critical_err)
{
	int big_error_count = 0;
	for (uint64_t p = 0; p < params_glwe->nn; p++)
	{
		double diff = pvdai_rnx_get_torus_distance(a->ptr[p], b->ptr[p]);

		PVDA_ASSERT_MSG(PVDA_LT(dbl, diff, critical_err), "Difference outside range (too big)");

		int cond = diff < max_err;

		if (!cond) big_error_count++;
	}

	// The count of 3 sigma outliers is about Poisson of mean 0.0027 N: this bound is exceeded with probability < 1e-7
	double mean   = 0.0027 * (double)params_glwe->nn;
	int max_fails = (int)(mean + 6 * sqrt(mean) + 4);
	PVDA_ASSERT_MSG(big_error_count <= max_fails, "Too many values not following the dist");
}

void assert_tnx_close_enough(uint64_t a, uint64_t b, uint64_t bits)
{
	uint64_t diff = pvdai_tnx_get_torus_distance(a, b);
	if (bits >= 64)
	{
		uint64_t max_diff = 1;
		PVDA_ASSERT(PVDA_LE(u64, diff, max_diff));
	}
	else
	{
		uint64_t max_diff = 1ULL << (64 - bits);
		PVDA_ASSERT(PVDA_LT(u64, diff, max_diff));
	}
}
void assert_tnx_close_enough_vec(uint64_t* a, uint64_t* b, uint64_t n, uint64_t bits)
{
	for (uint64_t i = 0; i < n; ++i) assert_tnx_close_enough(a[i], b[i], bits);
}

PvdaTestParamTable default_params_fn(void)
{
	static PvdaTstParams params[] = {
	    // Small base
	    {.nn = 64, .k = 1, .kappa = 4, .nb_limbs = 16, .ciphertext_nb_limbs_tilde = 16},
	    // Many limbs of a large base
	    {.nn = 64, .k = 1, .kappa = 19, .nb_limbs = 30, .ciphertext_nb_limbs_tilde = 30},
	    // k > 1
	    {.nn = 64, .k = 4, .kappa = 8, .nb_limbs = 45, .ciphertext_nb_limbs_tilde = 45},
	    // The mask has one limb more than the body
	    {.nn = 64, .k = 4, .kappa = 8, .nb_limbs = 44, .ciphertext_nb_limbs_tilde = 44},
	    // The input of the products has another number of limbs than the rows
	    {.nn = 64, .k = 4, .kappa = 8, .nb_limbs = 44, .ciphertext_nb_limbs_tilde = 45},
	};
	return PVDA_TEST_PARAMS(params);
}

PvdaTestParamTable full_scale_params_fn(void)
{
	static PvdaTstParams params[] = {
	    {.nn = 16384, .k = 1, .kappa = 19, .nb_limbs = 30, .ciphertext_nb_limbs_tilde = 30},
	};
	PvdaTestParamTable table = PVDA_TEST_PARAMS(params);
	// The precision does not depend on where the memory is
	if (is_backend_remote()) table.count = 0;
	return table;
}

int rnx_random_vec(PvdaRnx* res, const PvdaGlweParams* params_glwe)
{
	int status = -1;

	PvdaTnx* tmp_tnx = pvda_tnx_new(params_glwe->nn);

	pvda_tnx_sample_uniform(pvda_test_rng(), tmp_tnx);

	pvda_tnx_to_rnx(res, tmp_tnx);

	status = 0;
	pvda_tnx_free(tmp_tnx);
	return status;
}

/** @brief (a + b) mod m for a, b < m, without overflow. */
static uint64_t test_addmod(uint64_t a, uint64_t b, uint64_t m) { return a >= m - b ? a - (m - b) : a + b; }

uint64_t pvda_test_mulmod(uint64_t a, uint64_t b, uint64_t m)
{
	uint64_t r = 0;
	a %= m;
	while (b)
	{
		if (b & 1) r = test_addmod(r, a, m);
		a = test_addmod(a, a, m);
		b >>= 1;
	}
	return r;
}

/** @brief Reseeds pvda_test_rng from the random stream of the test. */
static void reseed_rng(void)
{
	PvdaSeed seed;
	pvda_test_rand_bytes(seed.bytes, PVDA_SEED_BYTES);
	pvda_test_set_rng(pvda_rng_get_default_type(), &seed);
}

PvdaBackend* pvda_test_backend(uint64_t nn)
{
	PvdaBackend* module = is_backend_remote() ? pvda_test_backend_new_remote(nn) : pvda_backend_new_spqlios(nn);
	if (module) reseed_rng();
	return module;
}

PvdaBackend* pvda_test_backend_new_host(uint64_t nn)
{
	PvdaBackend* module = pvda_backend_new_spqlios(nn);
	if (module) reseed_rng();
	return module;
}

const int64_t* pvda_test_biv_coefs(const PvdaBivView* a)
{
	int64_t* res = pvda_test_alloc(a->nb_limbs * a->nn * sizeof(int64_t));
	PVDA_ASSERT(PVDA_EQ(int, pvda_biv_store(a->backend, res, a), 0));
	return res;
}

const int64_t* pvda_test_glwe_coefs(const PvdaGlweView* a)
{
	const PvdaBivView limbs = pvda_glwe_get_biv(a);
	return pvda_test_biv_coefs(&limbs);
}

/** @brief The coefficients of nb_rows contiguous GLWE, from the first one. */
static const int64_t* rows_coefs(const PvdaGlweView* first, uint64_t nb_rows)
{
	PvdaBivView limbs = pvda_glwe_get_biv(first);
	limbs.nb_limbs *= nb_rows;
	return pvda_test_biv_coefs(&limbs);
}

const int64_t* pvda_test_gadget_coefs(const PvdaGadget* a)
{
	const PvdaGlweView first = pvda_gadget_get_row(a, 0);
	return rows_coefs(&first, a->params.nb_limbs);
}

const int64_t* pvda_test_ggsw_coefs(const PvdaGgsw* a)
{
	const PvdaGlweView first = pvda_ggsw_get_row(a, 0, 0);
	return rows_coefs(&first, a->params.in.nb_limbs);
}

int pvda_test_biv_is_equal(const PvdaBivView* a, const PvdaBivView* b)
{
	PVDA_ASSERT(a->nn == b->nn && a->nb_limbs == b->nb_limbs);
	return memcmp(pvda_test_biv_coefs(a), pvda_test_biv_coefs(b), a->nb_limbs * a->nn * sizeof(int64_t)) == 0;
}

int pvda_test_glwe_is_equal(const PvdaGlweView* a, const PvdaGlweView* b)
{
	const PvdaBivView a_limbs = pvda_glwe_get_biv(a);
	const PvdaBivView b_limbs = pvda_glwe_get_biv(b);
	return pvda_test_biv_is_equal(&a_limbs, &b_limbs);
}

void pvda_test_biv_fill(const PvdaBivView* res, int64_t value)
{
	int64_t* coefs = pvda_test_alloc(res->nb_limbs * res->nn * sizeof(int64_t));
	for (uint64_t i = 0; i < res->nb_limbs * res->nn; ++i) coefs[i] = value;
	PVDA_ASSERT(PVDA_EQ(int, pvda_biv_load(res->backend, res, coefs), 0));
}

PvdaBivView pvda_test_biv_get_even_limbs(const PvdaBiv* a)
{
	PvdaBivView res = a->v;
	res.nb_limbs /= 2;
	res.stride *= 2;
	return res;
}

void pvda_test_biv_set(const PvdaBivView* res, uint64_t limb, uint64_t coef, int64_t value)
{
	int64_t* coefs = pvda_test_alloc(res->nb_limbs * res->nn * sizeof(int64_t));
	PVDA_ASSERT(limb < res->nb_limbs && coef < res->nn);
	PVDA_ASSERT(PVDA_EQ(int, pvda_biv_store(res->backend, coefs, res), 0));
	coefs[limb * res->nn + coef] = value;
	PVDA_ASSERT(PVDA_EQ(int, pvda_biv_load(res->backend, res, coefs), 0));
}

static PvdaRng* test_rng;

PvdaRng* pvda_test_rng(void) { return test_rng; }

void pvda_test_set_rng(PvdaRngType type, const PvdaSeed* seed)
{
	pvda_rng_free(test_rng);
	test_rng = pvda_rng_new(type, seed);
	PVDA_ASSERT(test_rng != NULL);
}

PvdaGlweParams pvda_test_glwe_params(uint64_t nn, uint64_t k, uint64_t log2_base, uint64_t nb_limbs)
{
	PvdaGlweParams p;
	PVDA_ASSERT(PVDA_EQ(int, pvda_glwe_params_init(&p, nn, k, log2_base, nb_limbs), 0));
	return p;
}

const PvdaNoise pvda_test_no_noise = {PVDA_NOISE_NORMAL, 0};

int pvda_test_glwe_encrypt_tnx(const PvdaBackend* module, const PvdaGlweView* res, const PvdaGlweSkPrep* sk,
                               const PvdaTnx* m, const PvdaNoise* noise)
{
	PvdaBiv* phase = pvda_biv_new(module, res->params.nb_limbs_mask, res->params.log2_base);
	if (!phase) return -1;
	int status = pvda_tnx_to_biv(module, &phase->v, m, 0);
	if (status == 0) status = pvda_glwe_encrypt(module, pvda_test_rng(), res, sk, &phase->v, noise);
	pvda_biv_free(phase);
	return status;
}

int pvda_test_glwe_encrypt_rnx(const PvdaBackend* module, const PvdaGlweView* res, const PvdaGlweSkPrep* sk,
                               const PvdaRnx* m, const PvdaNoise* noise)
{
	PvdaBiv* phase = pvda_biv_new(module, res->params.nb_limbs_mask, res->params.log2_base);
	if (!phase) return -1;
	int status = pvda_rnx_to_biv(module, &phase->v, m, 0);
	if (status == 0) status = pvda_glwe_encrypt(module, pvda_test_rng(), res, sk, &phase->v, noise);
	pvda_biv_free(phase);
	return status;
}

void pvda_test_glwe_round_trip(const PvdaBackend* module, const PvdaGlweParams* params, const PvdaNoise* noise,
                               const PvdaBivView* res, const PvdaBivView* m)
{
	PvdaGlweSk* sk          = pvda_glwe_sk_new(params);
	PvdaGlweSkPrep* sk_prep = pvda_glwe_sk_prep_new(module, params);
	PvdaGlwe* ct            = pvda_glwe_new(module, params);
	PVDA_ASSERT(sk && sk_prep && ct);
	PVDA_ASSERT(pvda_glwe_sk_sample_ternary(pvda_test_rng(), sk) == 0);
	PVDA_ASSERT(pvda_glwe_sk_prepare(module, sk_prep, sk) == 0);
	PVDA_ASSERT(pvda_glwe_encrypt(module, pvda_test_rng(), &ct->v, sk_prep, m, noise) == 0);
	PVDA_ASSERT(pvda_glwe_decrypt(module, res, sk_prep, &ct->v) == 0);
	pvda_glwe_free(ct);
	pvda_glwe_sk_prep_free(sk_prep);
	pvda_glwe_sk_free(sk);
}

double pvda_test_glwe_epsilon(const PvdaGlweParams* params)
{
	return ldexp(1.0, -(int)(params->nb_limbs_body * params->log2_base));
}

int pvda_test_glwe_print(const PvdaBackend* module, const PvdaGlweView* a, const PvdaGlweSkPrep* sk, int n, int shft)
{
	PvdaBiv* dec = pvda_biv_new(module, a->params.nb_limbs_mask, a->params.log2_base);
	PvdaTnx* tnx = pvda_tnx_new(a->params.nn);
	int status   = (dec && tnx) ? pvda_glwe_decrypt(module, &dec->v, sk, a) : -1;
	if (status == 0) status = pvda_biv_to_tnx(module, tnx, &dec->v, 0);
	for (int i = 0; status == 0 && i < n; ++i)
	{
		if (shft)
			printf("%" PRIx64 " (%" PRIu64 ")  ", tnx->ptr[i], (tnx->ptr[i] + (UINT64_C(1) << (shft - 1))) >> shft);
		else
			printf("%" PRIx64 " (%" PRId64 ") ", tnx->ptr[i], (int64_t)tnx->ptr[i]);
	}
	pvda_biv_free(dec);
	pvda_tnx_free(tnx);
	return status;
}
