#include "heint.h"

#include <assert.h>
#include <math.h>
#include <stdint.h>
#include <stdlib.h>

#include "backend.h"
#include "backend_internal.h"
#include "bivariate_polynomial.h"
#include "logger.h"
#include "math_utils.h"
#include "montgomery_arith.h"
#include "univariate_polynomial.h"
#include "utils.h"

// =============================================
// |                                           |
// |              NTT tables                   |
// |                                           |
// =============================================

// Montgomery forms of the powers of a primitive 2N-th root of unity modulo t, and the rotation group 5^j mod 2N.
typedef struct heint_tables
{
	uint64_t t_tild;
	uint64_t r2modt;
	uint64_t* roots_m;  ///< 2N + 1 powers
	uint64_t* group;    ///< N powers of 5
} HeintTables;

static void tables_free(HeintTables* tb)
{
	free(tb->roots_m);
	free(tb->group);
}

static int tables_init(HeintTables* tb, uint64_t nn, uint64_t t)
{
	tb->t_tild  = montgomery_tild_32bit(t);
	tb->r2modt  = montgomery_r2modq_32bit(t);
	tb->roots_m = malloc((2 * nn + 1) * sizeof(uint64_t));
	tb->group   = malloc(nn * sizeof(uint64_t));
	if (!tb->roots_m || !tb->group)
	{
		tables_free(tb);
		return log_message(LOG_ERROR, "Memory allocation failed for the heint NTT tables");
	}

	uint64_t root = pvdai_ntt_get_root(nn, t);
	if (root == 0)
	{
		tables_free(tb);
		return log_message(LOG_ERROR, "No primitive 2N-th root of unity modulo t");
	}

	uint64_t v = 1;
	for (uint64_t i = 0; i < 2 * nn + 1; ++i)
	{
		tb->roots_m[i] = montgomery_encode_32bit(v, t, tb->t_tild, tb->r2modt);
		v              = (v * root) % t;
	}

	uint64_t g = 1;
	for (uint64_t i = 0; i < nn; ++i)
	{
		tb->group[i] = g;
		g            = (g * 5) & (2 * nn - 1);
	}
	return 0;
}

int internal_slow_intt_heint(const PvdaBackend* module, uint64_t* out_int, uint64_t* in, uint64_t t)
{
	int status  = -1;
	uint64_t nn = pvda_module_extract_nn(module);

	HeintTables tb;
	if (tables_init(&tb, nn, t) < 0) return -1;
	uint64_t t_tild        = tb.t_tild;
	uint64_t r2modt        = tb.r2modt;
	uint64_t* root_table_m = tb.roots_m;
	uint64_t log2n         = next_pow2_log(nn + 1);
	uint64_t twice_nn_mask = (1ull << log2n) - 1;
	uint64_t n_inv         = mod_inv(nn, t);

	uint64_t n_inv_m = montgomery_encode_32bit(n_inv, t, t_tild, r2modt);

	uint64_t* in_m = malloc(nn * sizeof(uint64_t));
	CHECK_ALLOC(in_m, "failed malloc in heint encoding");

	for (size_t i = 0; i < nn; ++i)
	{
		in_m[i] = montgomery_encode_32bit(in[i], t, t_tild, r2modt);
	}

	for (size_t i = 0; i < nn; ++i)
	{
		// Montgomery products are in [0, t): N of them can exceed 2^32, so accumulate on 64 bits
		// (N * t < 2^64 for any N < 2^33) and reduce mod t once at the end.
		uint64_t sum = 0;

		for (size_t j = 0; j < nn / 2; ++j)
		{
			uint64_t root_num = tb.group[j] * i;
			uint32_t p1_red   = montgomery_mult_32bit(in_m[j], root_table_m[(-root_num) & twice_nn_mask], t, t_tild);

			uint32_t p2_red =
			    montgomery_mult_32bit(in_m[j + nn / 2], root_table_m[root_num & twice_nn_mask], t, t_tild);

			sum += p1_red;
			sum += p2_red;
		}

		// Reduce first: sum * n_inv_m must stay below t * 2^32 for montgomery_red_32bit
		uint64_t sum_n_m = (sum % t) * n_inv_m;
		uint64_t sum_red = montgomery_red_32bit(sum_n_m, t, t_tild);
		uint64_t sum_dec = montgomery_decode_32bit(sum_red, t, t_tild);
		out_int[i]       = sum_dec;
	}
	status = 0;
cleanup:
	free(in_m);
	tables_free(&tb);
	return status;
}

int internal_slow_ntt_heint(const PvdaBackend* module, uint64_t* out_int, uint64_t* in, uint64_t t)
{
	int status = -1;

	uint64_t nn = pvda_module_extract_nn(module);

	HeintTables tb;
	if (tables_init(&tb, nn, t) < 0) return -1;
	uint64_t t_tild        = tb.t_tild;
	uint64_t r2modt        = tb.r2modt;
	uint64_t* root_table_m = tb.roots_m;
	uint64_t log2n         = next_pow2_log(nn + 1);
	uint64_t twice_nn_mask = (1ull << log2n) - 1;

	uint64_t* in_m = malloc(nn * sizeof(uint64_t));
	CHECK_ALLOC(in_m, "failed malloc in heint encoding");

	for (size_t i = 0; i < nn; ++i)
	{
		in_m[i] = montgomery_encode_32bit(in[i], t, t_tild, r2modt);
	}

	for (size_t i = 0; i < nn / 2; ++i)
	{
		// Montgomery products are in [0, t): N of them can exceed 2^32, so accumulate on 64 bits
		// (N * t < 2^64 for any N < 2^33). montgomery_decode_32bit accepts any input < t * 2^32,
		// so the sums can be decoded directly.
		uint64_t sum_1 = 0;
		uint64_t sum_2 = 0;

		for (size_t j = 0; j < nn; ++j)
		{
			uint64_t root_num = tb.group[i] * j;
			uint64_t air1     = montgomery_mult_32bit(in_m[j], root_table_m[(root_num)&twice_nn_mask], t, t_tild);
			uint64_t air2     = montgomery_mult_32bit(in_m[j], root_table_m[(-root_num) & twice_nn_mask], t, t_tild);

			sum_1 += air1;
			sum_2 += air2;
		}

		out_int[i]          = montgomery_decode_32bit(sum_1, t, t_tild);
		out_int[i + nn / 2] = montgomery_decode_32bit(sum_2, t, t_tild);
	}
	status = 0;
cleanup:
	free(in_m);
	tables_free(&tb);
	return status;
}

int heint_encode(const PvdaBackend* module, const GLWEParams* params_glwe, PolyBiv* out, uint64_t slots, int64_t t,
                 uint64_t* in)
{
	int status  = -1;
	uint64_t nn = pvda_module_extract_nn(module);

	assert(t <= (1ll << 31));

	uint64_t* out_int = malloc(nn * sizeof(uint64_t));
	uint64_t* out_tnx = malloc(nn * sizeof(uint64_t));
	double* out_rnx   = malloc(nn * sizeof(double));

	CHECK_ALLOC(out_int, "malloc failed in heint encoding");
	CHECK_ALLOC(out_tnx, "malloc failed in heint encoding");
	CHECK_ALLOC(out_rnx, "failed malloc in heint encoding");

	if (slots != nn) RAISE_ERROR("Unsupported (for now) number of slots != N");

	// Perform iNTT
	CHECK_CALL(internal_slow_intt_heint(module, out_int, in, t), "internal_slow_intt_heint failed in heint_encode");

	// Scale output
	double scale_fact = 1.0 / t;
	for (size_t i = 0; i < nn; ++i) out_rnx[i] = scale_fact * out_int[i];

	// Since all positions can share the same scale factor,
	// go rnx -> tnx -> biv since it is faster than the
	// direct rnx -> biv conversion (which supports different scales)
	CHECK_CALL(univ_rnx_to_tnx(params_glwe, out_tnx, out_rnx), "univ_rnx_to_tnx failed in heint_encode");
	CHECK_CALL(univ_tnx_to_biv(params_glwe, out, out_tnx, 0), "tnx_to_biv failed in heint_encode");

	status = 0;

cleanup:
	free(out_int);
	free(out_tnx);
	free(out_rnx);

	return status;
}

int heint_decode(const PvdaBackend* module, const GLWEParams* params_glwe, uint64_t* out, uint64_t slots, int64_t t,
                 PolyBiv* in)
{
	int status  = -1;
	uint64_t nn = pvda_module_extract_nn(module);

	assert(t <= (1ll << 31));

	uint64_t* tmp_tnx = malloc(nn * sizeof(uint64_t));
	double* in_rnx    = malloc(nn * sizeof(double));

	CHECK_ALLOC(tmp_tnx, "malloc failed in heint encoding");
	CHECK_ALLOC(in_rnx, "failed malloc in heint encoding");

	if (slots != nn) RAISE_ERROR("Unsupported (for now) number of slots != N");

	biv_to_univ_rnx(params_glwe, in_rnx, in, 0);

	// Use the [0,1) torus representation
	for (size_t i = 0; i < nn; ++i) in_rnx[i] = in_rnx[i] < 0 ? 1 + in_rnx[i] : in_rnx[i];

	// Scale and round
	for (size_t i = 0; i < nn; ++i) tmp_tnx[i] = llround(t * in_rnx[i]);

	CHECK_CALL(internal_slow_ntt_heint(module, out, tmp_tnx, t), "internal_slow_intt_heint failed in heint_decode");

	status = 0;

cleanup:
	free(tmp_tnx);
	free(in_rnx);

	return status;
}
