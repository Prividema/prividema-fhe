// Round trips of the schemes: random messages go through encode, encrypt, decrypt and decode, on every default
// parameter set.

#include <inttypes.h>
#include <math.h>
#include <stdint.h>
#include <stdlib.h>

#include "common/complex_internal.h"
#include "glwe_ciphertext.h"
#include "glwe_key.h"
#include "hefp.h"
#include "heint.h"
#include "pvda/poly/biv.h"
#include "pvda/poly/sample.h"
#include "pvda_test.h"
#include "test_utils.h"

typedef struct
{
	GLWESecretKey* sk;
	GLWESecretKeyPrepared* sk_prep;
	GLWECiphertext* ct;
	PvdaBiv* noise;
	PvdaBiv* dec;
} Session;

static Session session_new(const PvdaBackend* module, GLWEParams* params_glwe)
{
	Session s;
	s.sk      = new_glwe_secret_key(params_glwe);
	s.sk_prep = new_glwe_secret_key_prepared(module, params_glwe);
	s.ct      = new_glwe(params_glwe);
	s.noise   = pvda_biv_new(module, glwe_params_l_a(params_glwe), params_glwe->kappa);
	s.dec     = pvda_biv_new(module, glwe_params_l_a(params_glwe), params_glwe->kappa);
	PVDA_ASSERT(s.sk && s.sk_prep && s.ct && s.noise && s.dec);
	PVDA_ASSERT(glwe_sk_random_ternary(module, s.sk) == 0);
	PVDA_ASSERT(glwe_sk_prepare(module, s.sk_prep, s.sk) == 0);
	return s;
}

static void session_delete(Session* s)
{
	delete_glwe_secret_key(s->sk);
	delete_glwe_secret_key_prepared(s->sk_prep);
	delete_glwe(s->ct);
	pvda_biv_free(s->noise);
	pvda_biv_free(s->dec);
}

/** @brief Adds fresh noise to the encoded message, encrypts it and decrypts it into s->dec. */
static void encrypt_decrypt(const PvdaBackend* module, const GLWEParams* params_glwe, Session* s, PvdaBivView* msg)
{
	PVDA_ASSERT(pvda_glwe_sample_noise(module, params_glwe, &s->noise->v) == 0);
	PVDA_ASSERT(pvda_biv_add(module, msg, msg, &s->noise->v) == 0);
	PVDA_ASSERT(glwe_secret_encrypt_phase(module, s->ct, s->sk_prep, msg) == 0);
	PVDA_ASSERT(glwe_secret_decrypt(module, &s->dec->v, s->sk_prep, s->ct) == 0);
}

/** @brief The smallest prime t = 1 mod 2N with t > 2N, which heint needs (t <= 2^31). */
static uint64_t heint_modulus(uint64_t nn)
{
	for (uint64_t t = 2 * nn + 1;; t += 2 * nn)
	{
		int prime = 1;
		for (uint64_t d = 3; d * d <= t && prime; d += 2) prime = (t % d) != 0;
		if (prime) return t;
	}
}

PVDA_TEST_P(heint_roundtrip, encrypted_random_slots, PvdaTstParams, default_params_fn)
{
	INIT_PVDA_PARAMS_GLWE(param);
	uint64_t nn = params_glwe->nn;
	uint64_t t  = heint_modulus(nn);
	PVDA_ASSERT(PVDA_LE(u64, t, UINT64_C(1) << 31));

	Session s      = session_new(module, params_glwe);
	uint64_t* in   = malloc(nn * sizeof(uint64_t));
	uint64_t* out  = malloc(nn * sizeof(uint64_t));
	PvdaBiv* coded = pvda_biv_new(module, glwe_params_l_a(params_glwe), params_glwe->kappa);
	PVDA_ASSERT(in && out && coded);

	for (int round = 0; round < 2; ++round)
	{
		for (uint64_t i = 0; i < nn; ++i) in[i] = pvda_test_rand64() % t;
		// Boundary values in the first slots
		in[0] = 0;
		in[1] = t - 1;

		PVDA_ASSERT(heint_encode(module, params_glwe, &coded->v, nn, (int64_t)t, in) == 0);
		encrypt_decrypt(module, params_glwe, &s, &coded->v);
		PVDA_ASSERT(heint_decode(module, params_glwe, out, nn, (int64_t)t, &s.dec->v) == 0);

		for (uint64_t i = 0; i < nn; ++i)
			PVDA_ASSERT_MSG(PVDA_EQ(u64, out[i], in[i]), "slot %" PRIu64 " of %" PRIu64 ", t = %" PRIu64, i, nn, t);
	}

	free(in);
	free(out);
	pvda_biv_free(coded);
	session_delete(&s);
	DELETE_PVDA_PARAMS_GLWE;
}

PVDA_TEST_P(hefp_roundtrip, encrypted_random_slots, PvdaTstParams, default_params_fn)
{
	INIT_PVDA_PARAMS_GLWE(param);
	uint64_t nn = params_glwe->nn;

	Session s        = session_new(module, params_glwe);
	PvdaComplex* in  = malloc(nn / 2 * sizeof(PvdaComplex));
	PvdaComplex* out = malloc(nn / 2 * sizeof(PvdaComplex));
	PvdaBiv* coded   = pvda_biv_new(module, glwe_params_l_a(params_glwe), params_glwe->kappa);
	PVDA_ASSERT(in && out && coded);

	// Precision left after the noise: bits of the phase above the noise, minus the FFT growth of the decoding
	uint64_t precision_bits = params_glwe->kappa * glwe_params_l_a(params_glwe);
	for (uint64_t n_slots = 2; n_slots <= nn / 2; n_slots *= 8)  // hefp needs at least 2 slots
	{
		// Encoding shifts the coefficients right by `shift` bits (scale_bits = -shift), which keeps every encoded
		// coefficient below 1/4 in absolute value, so nothing wraps around the torus
		int shift          = 2 + (int)log2((double)n_slots);
		int64_t scale_bits = -shift;
		double max_err     = 0;
		for (uint64_t i = 0; i < n_slots; ++i)
		{
			in[i].re = ldexp((double)(pvda_test_rand64() >> 11), -52) - 1.0;  // uniform in [-1, 1)
			in[i].im = ldexp((double)(pvda_test_rand64() >> 11), -52) - 1.0;
		}

		PVDA_ASSERT(hefp_encode(module, params_glwe, &coded->v, n_slots, scale_bits, in) == 0);
		encrypt_decrypt(module, params_glwe, &s, &coded->v);
		PVDA_ASSERT(hefp_decode(module, params_glwe, out, n_slots, scale_bits, &s.dec->v) == 0);

		for (uint64_t i = 0; i < n_slots; ++i)
		{
			double err = pvdai_complex_get_abs(pvdai_complex_sub(out[i], in[i]));
			max_err    = err > max_err ? err : max_err;
		}
		// Noise of ~2^-(precision_bits - 4) per coefficient, summed over N coefficients and scaled back by 2^shift,
		// with a floor for the double-precision FFTs
		double bound = ldexp(1.0, 4 - (int)precision_bits + shift) * (double)nn * 4 + 1e-9;
		PVDA_TEST_LOG("n_slots %" PRIu64 ": max error %.3g (bound %.3g)", n_slots, max_err, bound);
		PVDA_ASSERT_MSG(max_err < bound && max_err < 1e-3, "n_slots %" PRIu64 ": max error %g, bound %g", n_slots,
		                max_err, bound);
	}

	free(in);
	free(out);
	pvda_biv_free(coded);
	session_delete(&s);
	DELETE_PVDA_PARAMS_GLWE;
}
