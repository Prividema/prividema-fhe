#include "heint.h"

#include <assert.h>
#include <math.h>
#include <stdint.h>
#include <stdlib.h>

#include "adapter/backend_internal.h"
#include "common/error_internal.h"
#include "common/log_internal.h"
#include "common/math_internal.h"
#include "montgomery_private.h"
#include "pvda/adapter/backend.h"
#include "pvda/poly/biv.h"
#include "pvda/poly/univ.h"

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
	tb->t_tild  = pvdai_montgomery_get_tilde(t);
	tb->r2modt  = pvdai_montgomery_get_r2(t);
	tb->roots_m = malloc((2 * nn + 1) * sizeof(uint64_t));
	tb->group   = malloc(nn * sizeof(uint64_t));
	if (!tb->roots_m || !tb->group)
	{
		tables_free(tb);
		return pvdai_log_print_error(PVDA_STATUS_ALLOC, "Memory allocation failed for the heint NTT tables");
	}

	uint64_t root = pvdai_ntt_get_root(nn, t);
	if (root == 0)
	{
		tables_free(tb);
		return pvdai_log_print_error(PVDA_STATUS_INVALID_ARGUMENT, "No primitive 2N-th root of unity modulo t");
	}

	uint64_t v = 1;
	for (uint64_t i = 0; i < 2 * nn + 1; ++i)
	{
		tb->roots_m[i] = pvdai_montgomery_encode(v, t, tb->t_tild, tb->r2modt);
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
	uint64_t nn = pvda_backend_get_nn(module);

	HeintTables tb;
	if (tables_init(&tb, nn, t) < 0) return -1;
	uint64_t t_tild        = tb.t_tild;
	uint64_t r2modt        = tb.r2modt;
	uint64_t* root_table_m = tb.roots_m;
	uint64_t log2n         = pvdai_u64_get_log2_ceil(nn + 1);
	uint64_t twice_nn_mask = (1ull << log2n) - 1;
	uint64_t n_inv         = pvdai_i64_invert_mod(nn, t);

	uint64_t n_inv_m = pvdai_montgomery_encode(n_inv, t, t_tild, r2modt);

	uint64_t* in_m = malloc(nn * sizeof(uint64_t));
	CHECK_ALLOC(in_m, "failed malloc in heint encoding");

	for (size_t i = 0; i < nn; ++i)
	{
		in_m[i] = pvdai_montgomery_encode(in[i], t, t_tild, r2modt);
	}

	for (size_t i = 0; i < nn; ++i)
	{
		// Montgomery products are in [0, t): N of them can exceed 2^32, so accumulate on 64 bits
		// (N * t < 2^64 for any N < 2^33) and reduce mod t once at the end.
		uint64_t sum = 0;

		for (size_t j = 0; j < nn / 2; ++j)
		{
			uint64_t root_num = tb.group[j] * i;
			uint32_t p1_red   = pvdai_montgomery_mul(in_m[j], root_table_m[(-root_num) & twice_nn_mask], t, t_tild);

			uint32_t p2_red = pvdai_montgomery_mul(in_m[j + nn / 2], root_table_m[root_num & twice_nn_mask], t, t_tild);

			sum += p1_red;
			sum += p2_red;
		}

		// Reduce first: sum * n_inv_m must stay below t * 2^32 for pvdai_montgomery_reduce
		uint64_t sum_n_m = (sum % t) * n_inv_m;
		uint64_t sum_red = pvdai_montgomery_reduce(sum_n_m, t, t_tild);
		uint64_t sum_dec = pvdai_montgomery_decode(sum_red, t, t_tild);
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

	uint64_t nn = pvda_backend_get_nn(module);

	HeintTables tb;
	if (tables_init(&tb, nn, t) < 0) return -1;
	uint64_t t_tild        = tb.t_tild;
	uint64_t r2modt        = tb.r2modt;
	uint64_t* root_table_m = tb.roots_m;
	uint64_t log2n         = pvdai_u64_get_log2_ceil(nn + 1);
	uint64_t twice_nn_mask = (1ull << log2n) - 1;

	uint64_t* in_m = malloc(nn * sizeof(uint64_t));
	CHECK_ALLOC(in_m, "failed malloc in heint encoding");

	for (size_t i = 0; i < nn; ++i)
	{
		in_m[i] = pvdai_montgomery_encode(in[i], t, t_tild, r2modt);
	}

	for (size_t i = 0; i < nn / 2; ++i)
	{
		// Montgomery products are in [0, t): N of them can exceed 2^32, so accumulate on 64 bits
		// (N * t < 2^64 for any N < 2^33). pvdai_montgomery_decode accepts any input < t * 2^32,
		// so the sums can be decoded directly.
		uint64_t sum_1 = 0;
		uint64_t sum_2 = 0;

		for (size_t j = 0; j < nn; ++j)
		{
			uint64_t root_num = tb.group[i] * j;
			uint64_t air1     = pvdai_montgomery_mul(in_m[j], root_table_m[(root_num)&twice_nn_mask], t, t_tild);
			uint64_t air2     = pvdai_montgomery_mul(in_m[j], root_table_m[(-root_num) & twice_nn_mask], t, t_tild);

			sum_1 += air1;
			sum_2 += air2;
		}

		out_int[i]          = pvdai_montgomery_decode(sum_1, t, t_tild);
		out_int[i + nn / 2] = pvdai_montgomery_decode(sum_2, t, t_tild);
	}
	status = 0;
cleanup:
	free(in_m);
	tables_free(&tb);
	return status;
}

int heint_encode(const PvdaBackend* module, const PvdaGlweParams* params_glwe, const PvdaBivView* out, uint64_t slots,
                 int64_t t, uint64_t* in)
{
	int status  = -1;
	uint64_t nn = pvda_backend_get_nn(module);
	(void)params_glwe;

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
	PvdaTnx tnx = {.nn = nn, .ptr = out_tnx};
	PvdaRnx rnx = {.nn = nn, .ptr = out_rnx};
	CHECK_CALL(pvda_rnx_to_tnx(&tnx, &rnx), "pvda_rnx_to_tnx failed in heint_encode");
	CHECK_CALL(pvda_tnx_to_biv(module, out, &tnx, 0), "pvda_tnx_to_biv failed in heint_encode");

	status = 0;

cleanup:
	free(out_int);
	free(out_tnx);
	free(out_rnx);

	return status;
}

int heint_decode(const PvdaBackend* module, const PvdaGlweParams* params_glwe, uint64_t* out, uint64_t slots, int64_t t,
                 const PvdaBivView* in)
{
	int status  = -1;
	uint64_t nn = pvda_backend_get_nn(module);
	(void)params_glwe;

	assert(t <= (1ll << 31));

	uint64_t* tmp_tnx = malloc(nn * sizeof(uint64_t));
	double* in_rnx    = malloc(nn * sizeof(double));

	CHECK_ALLOC(tmp_tnx, "malloc failed in heint encoding");
	CHECK_ALLOC(in_rnx, "failed malloc in heint encoding");

	if (slots != nn) RAISE_ERROR("Unsupported (for now) number of slots != N");

	PvdaRnx rnx = {.nn = nn, .ptr = in_rnx};
	CHECK_CALL(pvda_biv_to_rnx(module, &rnx, in, 0), "biv_to_rnx failed in heint_decode");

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
