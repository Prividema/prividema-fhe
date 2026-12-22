#ifndef PVDA_UTEST_UTILS
#define PVDA_UTEST_UTILS

#include <stdint.h>

#include "pvda/adapter/backend.h"
#include "pvda/adapter/rng.h"
#include "pvda/ggsw/gadget.h"
#include "pvda/ggsw/ggsw.h"
#include "pvda/ggsw/params.h"
#include "pvda/glwe/glwe.h"
#include "pvda/glwe/params.h"
#include "pvda/glwe/sk.h"
#include "pvda/poly/biv.h"
#include "pvda/poly/sample.h"
#include "pvda/poly/univ.h"
#include "pvda_test.h"

/*
 * Asserts (and fails a test if not met) the following condition:
 *
 * The difference between polynomials a and b coefficient-wise is over max_err at most 3*0.27% of the time.
 * (The 0.27% is the expected number of times a randomly sampled value from a normal dist. is more than 3
 * stdev from the mean)
 * The difference between polynomials a and b is, coefficient-wise, never equal or greater to critical_err.
 *
 * The first error value is intended to catch tests that are too noisy in general, while the second is a
 * failsafe in case a function, for example, is correct everywhere but one point.
 *
 * @param params_glwe   The GLWE params
 * @param a             A RnX polynomial
 * @param b             A RnX polynomial
 * @param max_err       Typically expected to be 3*sigma plus precision errors, this is the value that
 *                      should not be exceeded too many times
 * @param critical_err  A value for the difference that, if exceeded at any point, will immediately make
 *                      the test fail
 *
 */

void pvda_assert_polynomial_distance(const PvdaGlweParams* params_glwe, PvdaRnx* a, PvdaRnx* b, double max_err,
                                     double critical_err);

/**
 * @brief (a * b) mod m for any 64-bit operands (m > 0), without 128-bit integers.
 */
uint64_t pvda_test_mulmod(uint64_t a, uint64_t b, uint64_t m);

/**
 * @brief Given a number of bits of precision "bits", checks that 2 tnx values are not different by more than the error from using said precision
 * Fails the test if they are too far apart
 *
 * This function takes into account the errors that might be added during bivariate-univariate tnx conversion.
 * For that reason, it will at least tolerate a 1 bit difference between a and b in all cases,
 * even when the precision bits are higher than 64.
 *
 * @params a A TnX value
 * @params b A TnX value
 * @params bits the precision bits, usually something derived from K*l
 *
 */
void assert_tnx_close_enough(uint64_t a, uint64_t b, uint64_t bits);

void assert_tnx_close_enough_vec(uint64_t* a, uint64_t* b, uint64_t n, uint64_t bits);

typedef struct pvda_tst_params_t
{
	uint64_t nn;
	uint64_t k;
	uint64_t kappa;
	uint64_t nb_limbs;
	uint64_t ciphertext_nb_limbs_tilde;

	/** Can be :
	 * - =0 if one wants the default computation according to the other params
	 * - <0 to specify a power of 2
	 * - >0 to specify the exact value
	 */
	double sigma;
} PvdaTstParams;

/**
 * Internal use function to fill the sigma value of PvdaTstParams and get its value.
 *
 * The stdev can be specified in three ways:
 *
 * - A value of 0 will generate the default sigma, which is going to be 4 bits in the last limb: 2^(4-K*l_a)
 * - A positive value is taken as-is as a double
 * - A negative values is interpreted as an exponent r and sigma is set to 2^-r
 */
double generate_sigma(PvdaTstParams* p);

#define INIT_PVDA_PARAMS_BASE(PRS) PvdaBackend* module = pvda_test_backend((PRS)->nn);

#define DELETE_PVDA_PARAMS_BASE    pvda_backend_free(module);

#define INIT_PVDA_PARAMS_GLWE(PRS)                                                                                    \
	INIT_PVDA_PARAMS_BASE((PRS))                                                                                      \
	const PvdaGlweParams params_glwe_val = pvda_test_glwe_params((PRS)->nn, (PRS)->k, (PRS)->kappa, (PRS)->nb_limbs); \
	const PvdaGlweParams* params_glwe    = &params_glwe_val;                                                          \
	PvdaNoise noise                      = {PVDA_NOISE_UNIFORM_POW2, generate_sigma((PRS))};                          \
	(void)noise;

#define DELETE_PVDA_PARAMS_GLWE DELETE_PVDA_PARAMS_BASE

#define INIT_PVDA_PARAMS_GGSW(PRS)                                                                  \
	INIT_PVDA_PARAMS_GLWE((PRS))                                                                    \
	const PvdaGlweParams params_in_val =                                                            \
	    pvda_test_glwe_params((PRS)->nn, (PRS)->k, (PRS)->kappa, (PRS)->ciphertext_nb_limbs_tilde); \
	PvdaGgswParams params_ggsw_val;                                                                 \
	PVDA_ASSERT(pvda_ggsw_params_init(&params_ggsw_val, &params_in_val, params_glwe) == 0);         \
	const PvdaGgswParams* params_ggsw = &params_ggsw_val;                                           \
	(void)params_ggsw;

#define DELETE_PVDA_PARAMS_GGSW DELETE_PVDA_PARAMS_GLWE

#define INIT_PVDA_PARAMS_GGSWGAD(PRS)                                                                   \
	INIT_PVDA_PARAMS_GGSW((PRS))                                                                        \
	PvdaGadgetParams params_gadget_val;                                                                 \
	PVDA_ASSERT(pvda_gadget_params_init(&params_gadget_val, params_glwe, (PRS)->kappa,                  \
	                                    ((PRS)->ciphertext_nb_limbs_tilde + 1) / ((PRS)->k + 1)) == 0); \
	const PvdaGadgetParams* params_gadget = &params_gadget_val;

#define DELETE_PVDA_PARAMS_GGSWGAD DELETE_PVDA_PARAMS_GLWE
/**
 * @brief A new backend for ring dimension nn. Also reseeds pvda_test_rng from the test's random stream, so that a run
 * is replayed with the same --seed. NULL on failure.
 *
 * The environment variable PVDA_TEST_BACKEND selects the backend: spqlios (default), or remote, whose memory the host
 * cannot access (see remote_backend.h). Tests read and write coefficients through the functions below.
 */
PvdaBackend* pvda_test_backend(uint64_t nn);

/** @brief Same as pvda_test_backend, always with memory that the host can access. */
PvdaBackend* pvda_test_backend_new_host(uint64_t nn);

/** @brief A copy of the coefficients of a, limb after limb, valid until the end of the test. */
const int64_t* pvda_test_biv_coefs(const PvdaBivView* a);

/** @brief A copy of the limbs of a in memory order, valid until the end of the test. */
const int64_t* pvda_test_glwe_coefs(const PvdaGlweView* a);

/** @brief A copy of the rows of a in memory order, valid until the end of the test. */
const int64_t* pvda_test_gadget_coefs(const PvdaGadget* a);

/** @brief A copy of the rows of a in memory order, valid until the end of the test. */
const int64_t* pvda_test_ggsw_coefs(const PvdaGgsw* a);

/** @brief 1 if a and b have the same coefficients, for a and b of the same size. */
int pvda_test_biv_is_equal(const PvdaBivView* a, const PvdaBivView* b);

/** @brief 1 if a and b have the same coefficients, for a and b of the same layout. */
int pvda_test_glwe_is_equal(const PvdaGlweView* a, const PvdaGlweView* b);

/** @brief Sets every coefficient of res to value. */
void pvda_test_biv_fill(const PvdaBivView* res, int64_t value);

/** @brief Limbs 0, 2, 4... of a, as a view with a stride. */
PvdaBivView pvda_test_biv_get_even_limbs(const PvdaBiv* a);

/** @brief Sets one coefficient of res to value. */
void pvda_test_biv_set(const PvdaBivView* res, uint64_t limb, uint64_t coef, int64_t value);

/** @brief Shapes of GLWE, GGSW and gadgets, at a small ring dimension. */
PvdaTestParamTable default_params_fn(void);

/** @brief One set at a large ring dimension, for the operations whose precision depends on it. None on the remote backend. */
PvdaTestParamTable full_scale_params_fn(void);

/**
 * @brief Generates a RnX random vector uniformly sampled between -0.5 and 0.5
 *
 * No cryptographic guarantees are given about the output randomness
 *
 * @param res       The result.
 * @param res_size  The number of elements in the vector.
 *
 * @retval -1 if an error occurs.
 * @retval 0 otherwise.

 */
int rnx_random_vec(PvdaRnx* res, const PvdaGlweParams* params_glwe);
/** @brief GLWE layout, asserted valid. */
PvdaGlweParams pvda_test_glwe_params(uint64_t nn, uint64_t k, uint64_t log2_base, uint64_t nb_limbs);

/** @brief A noise of standard deviation 0. */
extern const PvdaNoise pvda_test_no_noise;

/** @brief The random generator of the running test, seeded by pvda_test_backend or pvda_test_set_rng. */
PvdaRng* pvda_test_rng(void);

/** @brief Replaces the generator returned by pvda_test_rng. The test fails if it cannot be created. */
void pvda_test_set_rng(PvdaRngType type, const PvdaSeed* seed);

/** @brief Encrypts a TnX message, converted to the nb_limbs_mask limbs of res. */
int pvda_test_glwe_encrypt_tnx(const PvdaBackend* module, const PvdaGlweView* res, const PvdaGlweSkPrep* sk,
                               const PvdaTnx* m, const PvdaNoise* noise);

/** @brief Encrypts an RnX message, converted to the nb_limbs_mask limbs of res. */
int pvda_test_glwe_encrypt_rnx(const PvdaBackend* module, const PvdaGlweView* res, const PvdaGlweSkPrep* sk,
                               const PvdaRnx* m, const PvdaNoise* noise);

/** @brief res = decryption of a fresh encryption of m under a new ternary key, for m of nb_limbs_mask limbs. */
void pvda_test_glwe_round_trip(const PvdaBackend* module, const PvdaGlweParams* params, const PvdaNoise* noise,
                               const PvdaBivView* res, const PvdaBivView* m);

/** @brief 2^-(log2_base * nb_limbs_body), the precision of the body of a ciphertext. */
double pvda_test_glwe_epsilon(const PvdaGlweParams* params);

/** @brief Decrypts a and prints its first n coefficients, rounded to shft bits if shft > 0. */
int pvda_test_glwe_print(const PvdaBackend* module, const PvdaGlweView* a, const PvdaGlweSkPrep* sk, int n, int shft);
#endif
