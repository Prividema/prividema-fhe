#include <inttypes.h>
#include <math.h>
#include <stdint.h>
#include <stdlib.h>
#include <string.h>

#include "adapter/backend_internal.h"
#include "glwe_ciphertext.h"
#include "glwe_key.h"
#include "glwe_params.h"
#include "pvda/adapter/backend.h"
#include "pvda/adapter/rng.h"
#include "pvda/common/status.h"
#include "pvda/poly/biv.h"
#include "pvda/poly/sample.h"
#include "pvda/poly/univ.h"
#include "pvda_test.h"
#include "test_utils.h"

// Tests of the library-side random polynomials, of the encryption noise types, and of the RNG of a backend being
// configurable independently of its arithmetic.

#define N 4096

/** @brief A backend whose RNG is seeded, so that the tests are reproducible. */
static PvdaBackend* new_test_module(uint64_t nn)
{
	PvdaSeed seed;
	for (int i = 0; i < PVDA_SEED_BYTES; ++i) seed.bytes[i] = (uint8_t)(3 * i + 1);
	PvdaBackend* module = pvda_test_backend(nn);
	PVDA_ASSERT((module) != NULL);
	PVDA_ASSERT(pvda_backend_set_rng(module, PVDA_RNG_CPU, &seed) == 0);
	return module;
}

static void mean_var(const double* x, uint64_t n, double* mean, double* var)
{
	double s = 0, s2 = 0;
	for (uint64_t i = 0; i < n; ++i) s += x[i];
	*mean = s / (double)n;
	for (uint64_t i = 0; i < n; ++i) s2 += (x[i] - *mean) * (x[i] - *mean);
	*var = s2 / (double)(n - 1);
}

static void mean_var_i64(const int64_t* x, uint64_t n, double* mean, double* var)
{
	double* d = malloc(n * sizeof(double));
	for (uint64_t i = 0; i < n; ++i) d[i] = (double)x[i];
	mean_var(d, n, mean, var);
	free(d);
}

/** @brief The first nb_limbs limbs of a. */
static PvdaBivView first_limbs(const PvdaBivView* a, uint64_t nb_limbs)
{
	PvdaBivView res = *a;
	res.nb_limbs    = nb_limbs;
	return res;
}

// =============================================
// |                                           |
// |                  PvdaZnx                  |
// |                                           |
// =============================================

PVDA_TEST(sample, znx_small_supports)
{
	PvdaBackend* module = new_test_module(1024);
	PvdaRng* rng        = pvdai_backend_get_rng(module);
	int64_t x[N];
	PvdaZnx xz = {.nn = N, .ptr = x};
	int seen[3];

	PVDA_ASSERT(PVDA_EQ(int, pvda_znx_sample_binary(rng, &xz), 0));
	for (int i = 0; i < N; ++i) PVDA_ASSERT(x[i] == 0 || x[i] == 1);

	memset(seen, 0, sizeof(seen));
	PVDA_ASSERT(PVDA_EQ(int, pvda_znx_sample_ternary(rng, &xz), 0));
	for (int i = 0; i < N; ++i)
	{
		PVDA_ASSERT(x[i] >= -1 && x[i] <= 1);
		seen[x[i] + 1] = 1;
	}
	PVDA_ASSERT(seen[0] && seen[1] && seen[2]);

	PVDA_ASSERT(PVDA_EQ(int, pvda_znx_sample_uniform(rng, &xz, 10, 12), 0));
	for (int i = 0; i < N; ++i) PVDA_ASSERT(x[i] >= 10 && x[i] <= 12);

	PVDA_ASSERT(PVDA_EQ(int, pvda_znx_sample_uniform_pow2(rng, &xz, 4), 0));
	for (int i = 0; i < N; ++i) PVDA_ASSERT(x[i] >= -8 && x[i] < 8);

	PVDA_ASSERT(PVDA_EQ(int, pvda_znx_sample_binomial(rng, &xz, 3), 0));
	for (int i = 0; i < N; ++i) PVDA_ASSERT(x[i] >= -3 && x[i] <= 3);

	pvda_backend_free(module);
}

PVDA_TEST(sample, znx_normal_is_rounded_gaussian)
{
	PvdaBackend* module = new_test_module(1024);
	PvdaRng* rng        = pvdai_backend_get_rng(module);
	int64_t* x          = malloc(16 * N * sizeof(int64_t));  // more than one internal chunk

	const double sigma = 40.0;
	PVDA_ASSERT(PVDA_EQ(int, pvda_znx_sample_normal(rng, &(PvdaZnx){.nn = 16 * N, .ptr = x}, sigma), 0));
	double mean, var;
	mean_var_i64(x, 16 * N, &mean, &var);
	PVDA_ASSERT_MSG(fabs(mean) < 6 * sigma / sqrt(16.0 * N), "mean %g", mean);
	// Rounding adds a variance of about 1/12
	PVDA_ASSERT_MSG(fabs(var / (sigma * sigma + 1.0 / 12) - 1) < 0.05, "var %g", var);

	// Samples that do not fit in an int64_t are rejected, and so is a negative sigma
	PvdaZnx x64 = {.nn = 64, .ptr = x};
	PVDA_ASSERT(PVDA_EQ(int, pvda_znx_sample_normal(rng, &x64, 1e30), PVDA_STATUS_INVALID_ARGUMENT));
	PVDA_ASSERT(PVDA_EQ(int, pvda_znx_sample_normal(rng, &x64, -1.0), PVDA_STATUS_INVALID_ARGUMENT));

	free(x);
	pvda_backend_free(module);
}

// =============================================
// |                                           |
// |             PvdaRnx / Tnx / ZnxMp         |
// |                                           |
// =============================================

PVDA_TEST(sample, rnx_uniform_and_normal)
{
	PvdaBackend* module = new_test_module(1024);
	PvdaRng* rng        = pvdai_backend_get_rng(module);
	double x[N];
	PvdaRnx xr = {.nn = N, .ptr = x};
	PvdaRnx x4 = {.nn = 4, .ptr = x};

	PVDA_ASSERT(PVDA_EQ(int, pvda_rnx_sample_uniform(rng, &xr, -0.5, 0.5), 0));
	for (int i = 0; i < N; ++i) PVDA_ASSERT(x[i] >= -0.5 && x[i] < 0.5);
	double mean, var;
	mean_var(x, N, &mean, &var);
	PVDA_ASSERT_MSG(fabs(var * 12 - 1) < 0.1, "var %g", var);

	PVDA_ASSERT(PVDA_EQ(int, pvda_rnx_sample_uniform(rng, &x4, 1.0, 1.0), PVDA_STATUS_INVALID_ARGUMENT));
	PVDA_ASSERT(PVDA_EQ(int, pvda_rnx_sample_uniform(rng, &x4, 2.0, 1.0), PVDA_STATUS_INVALID_ARGUMENT));
	PVDA_ASSERT(PVDA_EQ(int, pvda_rnx_sample_uniform(rng, &x4, 0.0, INFINITY), PVDA_STATUS_INVALID_ARGUMENT));

	PVDA_ASSERT(PVDA_EQ(int, pvda_rnx_sample_normal(rng, &xr, -2.0, 0.5), 0));
	mean_var(x, N, &mean, &var);
	PVDA_ASSERT_MSG(fabs(mean + 2.0) < 6 * 0.5 / sqrt((double)N), "mean %g", mean);
	PVDA_ASSERT_MSG(fabs(var / 0.25 - 1) < 0.15, "var %g", var);

	pvda_backend_free(module);
}

PVDA_TEST(sample, tnx_normal_wraps_on_the_torus)
{
	PvdaBackend* module = new_test_module(1024);
	PvdaRng* rng        = pvdai_backend_get_rng(module);
	uint64_t t[N];
	PvdaTnx tt = {.nn = N, .ptr = t};
	double x[N];

	// Small sigma: read back as signed numerators over 2^64
	const double sigma = ldexp(1.0, -20);
	PVDA_ASSERT(PVDA_EQ(int, pvda_tnx_sample_normal(rng, &tt, sigma), 0));
	for (int i = 0; i < N; ++i) x[i] = ldexp((double)(int64_t)t[i], -64);
	double mean, var;
	mean_var(x, N, &mean, &var);
	PVDA_ASSERT_MSG(fabs(sqrt(var) / sigma - 1) < 0.1, "stdev %g", sqrt(var));

	// Huge sigma: still valid torus elements (no overflow), roughly uniform
	PVDA_ASSERT(PVDA_EQ(int, pvda_tnx_sample_normal(rng, &tt, 1e6), 0));
	int neg = 0;
	for (int i = 0; i < N; ++i) neg += (int64_t)t[i] < 0;
	PVDA_ASSERT(neg > N / 2 - 300 && neg < N / 2 + 300);

	PVDA_ASSERT(PVDA_EQ(int, pvda_tnx_sample_uniform(rng, &tt), 0));
	neg = 0;
	for (int i = 0; i < N; ++i) neg += (int64_t)t[i] < 0;
	PVDA_ASSERT(neg > N / 2 - 300 && neg < N / 2 + 300);

	pvda_backend_free(module);
}

PVDA_TEST(sample, znx_mp_uniform_fills_every_word)
{
	PvdaBackend* module = new_test_module(1024);
	PvdaZnxMp* mp       = pvda_znx_mp_new(64, 5);
	PVDA_ASSERT(PVDA_EQ(int, pvda_znx_mp_sample_uniform(pvdai_backend_get_rng(module), mp), 0));

	// Every word position has its top bit set for some coefficient (probability of failure 2^-64 per word)
	for (uint64_t w = 0; w < 5; ++w)
	{
		int top = 0;
		for (uint64_t p = 0; p < 64; ++p) top |= (mp->ptr[p * 5 + w] >> 63) != 0;
		PVDA_ASSERT_MSG(top, "word %" PRIu64, w);
	}

	pvda_znx_mp_free(mp);
	pvda_backend_free(module);
}

// =============================================
// |                                           |
// |                  PvdaBiv                  |
// |                                           |
// =============================================

PVDA_TEST(sample, biv_uniform_and_binomial)
{
	PvdaBackend* module     = new_test_module(64);
	PvdaRng* rng            = pvdai_backend_get_rng(module);
	GLWEParams* params_glwe = new_glwe_params(64, 1, 8, 4 * 2, 0, NOISE_UNIFORM_POWER_OF_TWO);
	uint64_t l_a            = glwe_params_l_a(params_glwe);
	PvdaBiv* pol            = pvda_biv_new(module, l_a, params_glwe->kappa);

	// Limbs outside the view are left untouched
	for (uint64_t i = 0; i < l_a * 64; ++i) pol->v.ptr[i] = 1000;
	PvdaBivView head = first_limbs(&pol->v, 2);
	PVDA_ASSERT(PVDA_EQ(int, pvda_biv_sample_uniform(module, rng, &head), 0));
	for (uint64_t i = 0; i < 2 * 64; ++i) PVDA_ASSERT(pol->v.ptr[i] >= -128 && pol->v.ptr[i] < 128);
	for (uint64_t i = 2 * 64; i < l_a * 64; ++i) PVDA_ASSERT(PVDA_EQ(i64, pol->v.ptr[i], 1000));

	// Strided: only the nn coefficients of each limb are written
	int64_t buf[3 * 100];
	for (int i = 0; i < 300; ++i) buf[i] = 1000;
	PvdaBivView strided = {.backend = module, .nn = 64, .nb_limbs = 3, .log2_base = 8, .stride = 100, .ptr = buf};
	PVDA_ASSERT(PVDA_EQ(int, pvda_biv_sample_uniform_pow2(module, rng, &strided, 2), 0));
	for (int l = 0; l < 3; ++l)
		for (int p = 0; p < 100; ++p)
		{
			int64_t v = buf[l * 100 + p];
			if (p < 64)
				PVDA_ASSERT(v >= -2 && v < 2);
			else
				PVDA_ASSERT(PVDA_EQ(i64, v, 1000));
		}

	// Binomial: last limb only
	PVDA_ASSERT(PVDA_EQ(int, pvda_biv_sample_binomial(module, rng, &pol->v, 4), 0));
	for (uint64_t i = 0; i < (l_a - 1) * 64; ++i) PVDA_ASSERT(PVDA_EQ(i64, pol->v.ptr[i], 0));
	for (uint64_t i = (l_a - 1) * 64; i < l_a * 64; ++i) PVDA_ASSERT(pol->v.ptr[i] >= -4 && pol->v.ptr[i] <= 4);

	pvda_biv_free(pol);
	delete_glwe_params(params_glwe);
	pvda_backend_free(module);
}

PVDA_TEST(sample, biv_normal_needs_a_standard_deviation)
{
	PvdaBackend* module = new_test_module(1024);
	PvdaRng* rng        = pvdai_backend_get_rng(module);

	// Power-of-2 uniform noise has no defined stdev
	GLWEParams* params_pow2 = new_glwe_params(1024, 1, 19, 3 * 2, ldexp(1.0, -40), NOISE_UNIFORM_POWER_OF_TWO);
	PvdaBiv* pol            = pvda_biv_new(module, glwe_params_l_a(params_pow2), params_pow2->kappa);
	PVDA_ASSERT(isnan(glwe_params_stdev(params_pow2)));
	PVDA_ASSERT(PVDA_EQ(int, pvda_biv_sample_normal(module, rng, &pol->v, glwe_params_stdev(params_pow2)),
	                    PVDA_STATUS_INVALID_ARGUMENT));
	pvda_biv_free(pol);
	delete_glwe_params(params_pow2);

	const double sigma        = ldexp(1.0, -20);
	GLWEParams* params_normal = new_glwe_params(1024, 1, 19, 3 * 2, sigma, NOISE_NORMAL);
	pol                       = pvda_biv_new(module, glwe_params_l_a(params_normal), params_normal->kappa);
	double x[1024];
	PVDA_ASSERT(PVDA_EQ(int, pvda_biv_sample_normal(module, rng, &pol->v, glwe_params_stdev(params_normal)), 0));
	PVDA_ASSERT(PVDA_EQ(int, pvda_biv_to_rnx(module, &(PvdaRnx){.nn = 1024, .ptr = x}, &pol->v, 0), 0));
	double mean, var;
	mean_var(x, 1024, &mean, &var);
	PVDA_ASSERT_MSG(fabs(sqrt(var) / sigma - 1) < 0.15, "stdev %g", sqrt(var));

	pvda_biv_free(pol);
	delete_glwe_params(params_normal);
	pvda_backend_free(module);
}

PVDA_TEST(sample, biv_dft_uniform)
{
	PvdaBackend* module = new_test_module(64);
	PvdaRng* rng        = pvdai_backend_get_rng(module);
	PvdaBivDft* dft     = pvdai_biv_dft_new(module, 3);
	int64_t back[3 * 64];
	PvdaBivView back_biv = {.backend = module, .nn = 64, .nb_limbs = 3, .log2_base = 5, .stride = 64, .ptr = back};

	PVDA_ASSERT(PVDA_EQ(int, pvda_biv_dft_sample_uniform_pow2(module, rng, dft, 3, 5), 0));
	PVDA_ASSERT(PVDA_EQ(int, pvdai_biv_dft_to_coef(module, &back_biv, dft, 3, NULL), 0));
	// The inverse DFT is unnormalized: coefficients are those of the sampled polynomials scaled by the backend.
	// Here we only check that something non-trivial was transformed.
	int nonzero = 0;
	for (int i = 0; i < 3 * 64; ++i) nonzero += back[i] != 0;
	PVDA_ASSERT(nonzero > 0);
	PVDA_ASSERT(PVDA_EQ(int, pvda_biv_dft_sample_uniform_pow2(module, rng, dft, 3, 0), PVDA_STATUS_INVALID_ARGUMENT));

	pvdai_biv_dft_free(module, dft);
	pvda_backend_free(module);
}

// =============================================
// |                                           |
// |                  Noise                    |
// |                                           |
// =============================================

typedef struct
{
	NoiseType type;
	int check_variance;  // NOISE_UNIFORM_POWER_OF_TWO picks the smallest power of 2 covering sigma: no exact stdev
} NoiseCase;

static const NoiseCase noise_cases[] = {
    {NOISE_UNIFORM_POWER_OF_TWO, 0},
    {NOISE_UNIFORM, 1},
    {NOISE_BINOMIAL, 1},
    {NOISE_NORMAL, 1},
};

PVDA_TEST(noise, every_noise_type_on_last_limb)
{
	PvdaBackend* module = pvda_test_backend(1024);

	// K * l_a = 57 bits, sigma = 2^-50: rescaled stdev 2^7 on the last limb
	for (size_t c = 0; c < sizeof(noise_cases) / sizeof(noise_cases[0]); ++c)
	{
		GLWEParams* params_glwe = new_glwe_params(1024, 1, 19, 3 * 2, ldexp(1.0, -50), noise_cases[c].type);
		PVDA_ASSERT_MSG((params_glwe) != NULL, "noise type %d", noise_cases[c].type);
		uint64_t l_a = glwe_params_l_a(params_glwe);

		PvdaBiv* noisy = pvda_biv_new(module, l_a, params_glwe->kappa);
		uint64_t l     = noisy->v.nb_limbs;
		int64_t* last  = malloc(16 * 1024 * sizeof(int64_t));
		for (int r = 0; r < 16; ++r)
		{
			for (uint64_t i = 0; i < l * 1024; ++i) noisy->v.ptr[i] = 77;  // overwritten everywhere
			PVDA_ASSERT_MSG(PVDA_EQ(int, pvda_glwe_sample_noise(module, params_glwe, &noisy->v), 0), "noise type %d",
			                noise_cases[c].type);
			for (uint64_t i = 0; i < (l_a - 1) * 1024; ++i) PVDA_ASSERT(PVDA_EQ(i64, noisy->v.ptr[i], 0));
			for (uint64_t i = l_a * 1024; i < l * 1024; ++i) PVDA_ASSERT(PVDA_EQ(i64, noisy->v.ptr[i], 0));
			memcpy(last + r * 1024, noisy->v.ptr + (l_a - 1) * 1024, 1024 * sizeof(int64_t));
		}

		double mean, var;
		mean_var_i64(last, 16 * 1024, &mean, &var);
		PVDA_ASSERT_MSG(var > 0, "noise type %d", noise_cases[c].type);
		if (noise_cases[c].check_variance)
		{
			double expected = ldexp(glwe_params_stdev(params_glwe), 57);
			PVDA_ASSERT_MSG(fabs(sqrt(var) / expected - 1) < 0.05, "noise type %d: stdev %g, expected %g",
			                noise_cases[c].type, sqrt(var), expected);
			PVDA_ASSERT_MSG(fabs(sqrt(var) / 128.0 - 1) < 0.05, "noise type %d: stdev %g", noise_cases[c].type,
			                sqrt(var));
		}

		free(last);
		pvda_biv_free(noisy);
		delete_glwe_params(params_glwe);
	}
	pvda_backend_free(module);
}

PVDA_TEST(noise, strided_and_invalid_outputs)
{
	PvdaBackend* module     = new_test_module(64);
	GLWEParams* params_glwe = new_glwe_params(64, 1, 19, 3 * 2, ldexp(1.0, -50), NOISE_NORMAL);
	uint64_t l_a            = glwe_params_l_a(params_glwe);
	uint64_t kappa          = params_glwe->kappa;

	// Strided output: only the nn coefficients of each limb are written
	int64_t buf[3 * 100];
	for (int i = 0; i < 300; ++i) buf[i] = 1000;
	PvdaBivView strided = {.backend = module, .nn = 64, .nb_limbs = l_a, .log2_base = kappa, .stride = 100, .ptr = buf};
	PVDA_ASSERT(PVDA_EQ(int, pvda_glwe_sample_noise(module, params_glwe, &strided), 0));
	int nonzero = 0;
	for (uint64_t l = 0; l < l_a; ++l)
		for (int p = 0; p < 100; ++p)
		{
			int64_t v = buf[l * 100 + p];
			if (p >= 64)
				PVDA_ASSERT(PVDA_EQ(i64, v, 1000));
			else if (l + 1 < l_a)
				PVDA_ASSERT(PVDA_EQ(i64, v, 0));
			else
				nonzero += v != 0;
		}
	PVDA_ASSERT(nonzero > 0);

	// Too few limbs, wrong ring dimension
	PvdaBivView short_biv = {
	    .backend = module, .nn = 64, .nb_limbs = l_a - 1, .log2_base = kappa, .stride = 64, .ptr = buf};
	PVDA_ASSERT(PVDA_EQ(int, pvda_glwe_sample_noise(module, params_glwe, &short_biv), PVDA_STATUS_SIZE_MISMATCH));
	PvdaBivView wrong_nn = {.backend = module, .nn = 32, .nb_limbs = l_a, .log2_base = kappa, .stride = 32, .ptr = buf};
	PVDA_ASSERT(PVDA_EQ(int, pvda_glwe_sample_noise(module, params_glwe, &wrong_nn), PVDA_STATUS_SIZE_MISMATCH));

	delete_glwe_params(params_glwe);
	pvda_backend_free(module);
}

PVDA_TEST(noise, binomial_rejects_huge_noise)
{
	// Rescaled stdev 2^17: n = 2^36 trials per sample is refused
	PVDA_ASSERT((new_glwe_params(1024, 1, 19, 3 * 2, ldexp(1.0, -40), NOISE_BINOMIAL)) == NULL);
}

PVDA_TEST(noise, encrypt_decrypt_with_every_noise_type)
{
	PvdaBackend* module = pvda_test_backend(1024);

	for (size_t c = 0; c < sizeof(noise_cases) / sizeof(noise_cases[0]); ++c)
	{
		const double sigma      = ldexp(1.0, -50);
		GLWEParams* params_glwe = new_glwe_params(1024, 1, 19, 3 * 2, sigma, noise_cases[c].type);
		uint64_t l_a            = glwe_params_l_a(params_glwe);

		GLWESecretKey* sk              = new_glwe_secret_key(params_glwe);
		GLWESecretKeyPrepared* sk_prep = new_glwe_secret_key_prepared(module, params_glwe);
		PvdaBiv* m                     = pvda_biv_new(module, l_a, params_glwe->kappa);
		PvdaBiv* phase                 = pvda_biv_new(module, l_a, params_glwe->kappa);
		PvdaBiv* dec                   = pvda_biv_new(module, l_a, params_glwe->kappa);
		GLWECiphertext* ct             = new_glwe(params_glwe);
		double m_rnx[1024], dec_rnx[1024];
		PvdaBivView m_head = first_limbs(&m->v, 2);

		PVDA_ASSERT(glwe_sk_random_binary(module, sk) == 0);
		PVDA_ASSERT(glwe_sk_prepare(module, sk_prep, sk) == 0);
		PVDA_ASSERT(PVDA_EQ(int, pvda_biv_sample_uniform(module, pvdai_backend_get_rng(module), &m_head), 0));

		PVDA_ASSERT(PVDA_EQ(int, pvda_glwe_sample_noise(module, params_glwe, &phase->v), 0));
		PVDA_ASSERT(PVDA_EQ(int, pvda_biv_add(module, &phase->v, &phase->v, &m->v), 0));
		PVDA_ASSERT(glwe_secret_encrypt_phase(module, ct, sk_prep, &phase->v) == 0);
		PVDA_ASSERT(glwe_secret_decrypt(module, &dec->v, sk_prep, ct) == 0);

		PVDA_ASSERT(PVDA_EQ(int, pvda_biv_to_rnx(module, &(PvdaRnx){.nn = 1024, .ptr = m_rnx}, &m->v, 0), 0));
		PVDA_ASSERT(PVDA_EQ(int, pvda_biv_to_rnx(module, &(PvdaRnx){.nn = 1024, .ptr = dec_rnx}, &dec->v, 0), 0));
		// Every noise type has a stdev of about sigma (power-of-2 uniform: at most 2 sigma), so errors stay < 16 sigma
		for (int p = 0; p < 1024; ++p)
		{
			double err = fabs(remainder(dec_rnx[p] - m_rnx[p], 1.0));
			PVDA_ASSERT_MSG(err < 16 * sigma, "noise type %d: coef %d error %g", noise_cases[c].type, p, err);
		}

		delete_glwe(ct);
		pvda_biv_free(dec);
		pvda_biv_free(phase);
		pvda_biv_free(m);
		delete_glwe_secret_key_prepared(sk_prep);
		delete_glwe_secret_key(sk);
		delete_glwe_params(params_glwe);
	}
	pvda_backend_free(module);
}

// =============================================
// |                                           |
// |        Seeded RNG of the backend          |
// |                                           |
// =============================================

/** @brief Generates a key and encrypts a fixed message with a backend whose RNG is seeded with the given type. */
static void seeded_encryption(PvdaRngType type, const PvdaSeed* seed, int64_t* sk_out, GLWECiphertext* ct_out,
                              GLWEParams* params_glwe)
{
	PvdaBackend* module = pvda_test_backend(params_glwe->nn);
	PVDA_ASSERT(pvda_backend_set_rng(module, type, seed) == 0);

	GLWESecretKey* sk              = new_glwe_secret_key(params_glwe);
	GLWESecretKeyPrepared* sk_prep = new_glwe_secret_key_prepared(module, params_glwe);
	PvdaBiv* phase                 = pvda_biv_new(module, glwe_params_l_a(params_glwe), params_glwe->kappa);

	PVDA_ASSERT(glwe_sk_random_ternary(module, sk) == 0);
	PVDA_ASSERT(glwe_sk_prepare(module, sk_prep, sk) == 0);
	PVDA_ASSERT(PVDA_EQ(int, pvda_glwe_sample_noise(module, params_glwe, &phase->v), 0));
	PVDA_ASSERT(glwe_secret_encrypt_phase(module, ct_out, sk_prep, &phase->v) == 0);
	memcpy(sk_out, sk->values, params_glwe->nn * params_glwe->k * sizeof(int64_t));

	pvda_biv_free(phase);
	delete_glwe_secret_key_prepared(sk_prep);
	delete_glwe_secret_key(sk);
	pvda_backend_free(module);
}

PVDA_TEST(rng_in_module, same_seed_same_key_and_ciphertext)
{
	GLWEParams* params_glwe = new_glwe_params(256, 2, 19, 3 * 3, ldexp(1.0, -50), NOISE_NORMAL);
	uint64_t sk_len         = params_glwe->nn * params_glwe->k;

	for (int t = 0; t < 2; ++t)
	{
		PvdaRngType type = t ? PVDA_RNG_OPENSSL : PVDA_RNG_CPU;
		if (!pvda_rng_is_available(type)) continue;

		PvdaSeed seed, other;
		PVDA_ASSERT(pvda_seed_sample(&seed) == 0);
		PVDA_ASSERT(pvda_seed_sample(&other) == 0);

		int64_t* sk_a        = malloc(sk_len * sizeof(int64_t));
		int64_t* sk_b        = malloc(sk_len * sizeof(int64_t));
		int64_t* sk_c        = malloc(sk_len * sizeof(int64_t));
		GLWECiphertext* ct_a = new_glwe(params_glwe);
		GLWECiphertext* ct_b = new_glwe(params_glwe);
		GLWECiphertext* ct_c = new_glwe(params_glwe);

		seeded_encryption(type, &seed, sk_a, ct_a, params_glwe);
		seeded_encryption(type, &seed, sk_b, ct_b, params_glwe);
		seeded_encryption(type, &other, sk_c, ct_c, params_glwe);

		PVDA_ASSERT_MSG(memcmp(sk_a, sk_b, sk_len * sizeof(int64_t)) == 0, "type %d", type);
		PVDA_ASSERT_MSG(memcmp(ct_a->vec, ct_b->vec, glwe_params_bytes(params_glwe)) == 0, "type %d", type);
		PVDA_ASSERT_MSG(memcmp(ct_a->vec, ct_c->vec, glwe_params_bytes(params_glwe)) != 0, "type %d", type);

		delete_glwe(ct_a);
		delete_glwe(ct_b);
		delete_glwe(ct_c);
		free(sk_a);
		free(sk_b);
		free(sk_c);
	}
	delete_glwe_params(params_glwe);
}
