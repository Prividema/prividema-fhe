#include "glwe_params.h"

#include <math.h>
#include <stdlib.h>
#include <string.h>

#include "adapter/backend_internal.h"
#include "common/error_internal.h"
#include "common/log_internal.h"
#include "pvda/common/status.h"
#include "pvda/poly/sample.h"

GLWEParams* new_glwe_params(uint64_t nn, uint64_t k, uint64_t kappa, uint64_t nb_limbs, double sigma,
                            NoiseType noise_type)
{
	GLWEParams* params_glwe = malloc(sizeof(GLWEParams));
	CHECK_ALLOC(params_glwe, "params' malloc failed in new_glwe_ct_params");

	params_glwe->nn                  = nn;
	params_glwe->k                   = k;
	params_glwe->kappa               = kappa;
	params_glwe->ciphertext_nb_limbs = nb_limbs;
	params_glwe->noise_type          = noise_type;

	if (nn == 0) RAISE_ERROR("new_glwe_params: nn must be positive");
	if (k == 0) RAISE_ERROR("new_glwe_params: k must be positive");
	if (kappa == 0 || kappa > 63) RAISE_ERROR("new_glwe_params: kappa must be in [1, 63]");
	if (!isfinite(sigma) || sigma < 0) RAISE_ERROR("new_glwe_params: sigma must be finite and non-negative");
	{
		// Only l_b = l_a and l_b = l_a - 1 are supported by the memory layout
		uint64_t l_a = glwe_params_l_a(params_glwe);
		uint64_t l_b = glwe_params_l_b(params_glwe);
		if (l_a == 0 || nb_limbs < k * l_a || (l_b != l_a && l_b + 1 != l_a))
			RAISE_ERROR("new_glwe_params: n_limbs must be k * l_a + l_b with l_a >= 1 and l_b in {l_a - 1, l_a}");
	}

	double rescaled_noise = ldexp(sigma, (int)kappa * (int)glwe_params_l_a(params_glwe));

	if (rescaled_noise > ldexp(1.0, 63)) RAISE_ERROR("Noise did not fit in the bivariate parameters (too big)");
	if (rescaled_noise < 1 && sigma != 0) RAISE_ERROR("Noise did not fit in bivariate parameters (too small)");

	switch (noise_type)
	{
		case NOISE_UNIFORM_POWER_OF_TWO: {
			// Placeholder sigma
			if (sigma == 0)
			{
				params_glwe->fast_uniform_nb_bits = 0;
				break;
			}
			double range                      = sqrt(3.0) * rescaled_noise;
			uint64_t log_2                    = ceil(log2(range));
			params_glwe->fast_uniform_nb_bits = log_2;
			break;
		}
		case NOISE_UNIFORM: {
			// Uniform on [-B, B] has variance B(B+1)/3 ~ (B^2)/3
			params_glwe->uniform_range = (int64_t)llround(sqrt(3.0) * rescaled_noise);
			break;
		}
		case NOISE_BINOMIAL: {
			// Centered binomial B(n, 1/2) - n/2 has variance n/4, with n even (n = 2 * eta)
			double n = 4.0 * rescaled_noise * rescaled_noise;
			if (n > 0x1p30) RAISE_ERROR("Noise too big for binomial sampling (n > 2^30), use NOISE_NORMAL instead");
			uint64_t eta            = (uint64_t)ceil(n / 2.0);
			params_glwe->binomial_n = 2 * eta;
			break;
		}
		case NOISE_NORMAL: {
			params_glwe->normal_sigma = sigma;
			break;
		}
		default:
			RAISE_ERROR("Trying to use a non-implemented noise type");
	}

	return params_glwe;
cleanup:
	free(params_glwe);
	return NULL;
}

void delete_glwe_params(GLWEParams* params_glwe) { free(params_glwe); }

uint64_t glwe_params_l_a(const GLWEParams* params_glwe)
{
	return (params_glwe->ciphertext_nb_limbs + 1) / (params_glwe->k + 1);
}

uint64_t glwe_params_l_b(const GLWEParams* params_glwe)
{
	return params_glwe->ciphertext_nb_limbs - params_glwe->k * glwe_params_l_a(params_glwe);
}

uint64_t glwe_params_n_limbs(const GLWEParams* params_glwe) { return params_glwe->ciphertext_nb_limbs; }

double glwe_params_stdev(const GLWEParams* params_glwe)
{
	switch (params_glwe->noise_type)
	{
		case NOISE_UNIFORM_POWER_OF_TWO:
			return NAN;
		case NOISE_UNIFORM: {
			double b = (double)params_glwe->uniform_range;
			return ldexp(sqrt(b * (b + 1.0) / 3.0), -(int)params_glwe->kappa * (int)glwe_params_l_a(params_glwe));
		}
		case NOISE_NORMAL:
			// normal_sigma is stored on the torus scale (see new_glwe_params)
			return params_glwe->normal_sigma;
		case NOISE_BINOMIAL:
			return ldexp(0.5 * sqrt((double)params_glwe->binomial_n),
			             -(int)params_glwe->kappa * (int)glwe_params_l_a(params_glwe));
	}
	return NAN;
}

uint64_t glwe_params_bytes(const GLWEParams* params_glwe)
{
	uint64_t nn = params_glwe->nn;
	return glwe_params_n_limbs(params_glwe) * nn * sizeof(int64_t);
}
uint64_t glwe_coef_number(const GLWEParams* params_glwe) { return glwe_params_n_limbs(params_glwe) * params_glwe->nn; }

double glwe_bivariate_epsilon(const GLWEParams* params_glwe)
{
	return ldexp(1.0, -(int)(glwe_params_l_b(params_glwe) * params_glwe->kappa));
}

/** @brief Samples the nn integer noise coefficients of the last limb, according to the noise type. */
static int sample_last_limb_noise(const PvdaBackend* module, const GLWEParams* params_glwe, PvdaZnx* err)
{
	PvdaRng* rng = pvdai_backend_get_rng(module);
	switch (params_glwe->noise_type)
	{
		case NOISE_UNIFORM_POWER_OF_TWO:
			if (params_glwe->fast_uniform_nb_bits == 0) break;
			return pvda_znx_sample_uniform_pow2(rng, err, params_glwe->fast_uniform_nb_bits);
		case NOISE_UNIFORM:
			return pvda_znx_sample_uniform(rng, err, -params_glwe->uniform_range, params_glwe->uniform_range);
		case NOISE_BINOMIAL:
			return pvda_znx_sample_binomial(rng, err, params_glwe->binomial_n / 2);
		case NOISE_NORMAL: {
			double rescaled =
			    ldexp(params_glwe->normal_sigma, (int)params_glwe->kappa * (int)glwe_params_l_a(params_glwe));
			if (rescaled == 0) break;
			return pvda_znx_sample_normal(rng, err, rescaled);
		}
		default:
			return pvdai_log_print_error(PVDA_STATUS_INVALID_ARGUMENT, "Noise type not implemented");
	}
	pvdai_log_print(PVDA_LOG_WARN, "Using error/noise with stdev 0");
	memset(err->ptr, 0, err->nn * sizeof(int64_t));
	return 0;
}

int pvda_glwe_sample_noise(const PvdaBackend* module, const GLWEParams* params_glwe, const PvdaBivView* res)
{
	PvdaStatus status = PVDA_STATUS_OK;
	int64_t* buf      = NULL;
	uint64_t l_a      = glwe_params_l_a(params_glwe);
	if (res->nn != params_glwe->nn || res->nb_limbs < l_a)
		PVDA_FAIL(PVDA_STATUS_SIZE_MISMATCH, "pvda_glwe_sample_noise: res does not match the parameters");

	uint64_t nn = res->nn;
	buf         = calloc(res->nb_limbs * nn, sizeof(int64_t));
	PVDA_TRY_ALLOC(buf);
	PvdaZnx err = {.nn = nn, .ptr = buf + (l_a - 1) * nn};
	PVDA_TRY(sample_last_limb_noise(module, params_glwe, &err));
	PVDA_TRY(pvdai_biv_load(module, res, buf));

cleanup:
	free(buf);
	return status;
}
