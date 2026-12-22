#include <inttypes.h>
#include <math.h>
#include <stdint.h>
#include <stdlib.h>
#include <string.h>

#include "adapter/backend_internal.h"
#include "common/math_internal.h"
#include "pvda/common/status.h"
#include "pvda/poly/biv.h"
#include "pvda/poly/sample.h"
#include "pvda/poly/univ.h"
#include "pvda_test.h"
#include "random_params.h"
#include "test_utils.h"

// Properties of the polynomial layer, on random ring dimensions, bases, numbers of limbs and strides.

#define DRAWS           60

#define ASSERT_OK(call) PVDA_ASSERT(PVDA_EQ(int, (call), PVDA_STATUS_OK))

/** @brief A polynomial of nb_limbs normalized limbs. */
static PvdaBiv* new_normalized(const PvdaBackend* be, uint64_t nb_limbs, uint64_t log2_base)
{
	PvdaBiv* a = pvda_biv_new(be, nb_limbs, log2_base);
	PVDA_ASSERT(a != NULL);
	ASSERT_OK(pvda_biv_sample_uniform(be, pvda_test_rng(), &a->v));
	return a;
}

/** @brief Words that hold bits bits and a sign. */
static uint64_t words_for(uint64_t bits) { return bits / 64 + 1; }

/** @brief round(a · 2^bits), as a new polynomial. */
static PvdaZnxMp* new_value(const PvdaBackend* be, const PvdaBivView* a, uint64_t bits)
{
	PvdaZnxMp* res = pvda_znx_mp_new(a->nn, words_for(bits));
	PVDA_ASSERT(res != NULL);
	ASSERT_OK(pvda_biv_to_znx_mp(be, res, a, (int64_t)bits));
	return res;
}

/**
 * @brief Asserts that a and b are equal modulo 2^bits up to max_diff, their words above bits being ignored. The
 * difference must fit in 62 bits.
 */
static void assert_near_mod(const PvdaZnxMp* a, const PvdaZnxMp* b, uint64_t bits, uint64_t max_diff)
{
	const uint64_t nw = a->nb_words;
	for (uint64_t p = 0; p < a->nn; ++p)
	{
		// d = a - b, sign-extended from bit bits - 1
		uint64_t d[16];
		uint64_t borrow = 0;
		PVDA_ASSERT(nw <= 16 && bits >= 1 && bits <= 64 * nw);
		for (uint64_t w = 0; w < nw; ++w)
		{
			uint64_t x = a->ptr[p * nw + w], y = b->ptr[p * nw + w];
			d[w]   = x - y - borrow;
			borrow = x < y || (x == y && borrow);
		}
		uint64_t top = (bits - 1) / 64, shift = 63 - (bits - 1) % 64;
		uint64_t sign = (d[top] >> ((bits - 1) % 64)) & 1 ? UINT64_MAX : 0;
		d[top]        = (d[top] << shift) >> shift;
		if (sign && shift) d[top] |= UINT64_MAX << (64 - shift);
		for (uint64_t w = 1; w <= top; ++w) PVDA_ASSERT_MSG(d[w] == sign, "coef %" PRIu64 " word %" PRIu64, p, w);
		uint64_t mag = sign ? 0 - d[0] : d[0];
		PVDA_ASSERT_MSG(PVDA_LE(u64, mag, max_diff), "coef %" PRIu64, p);
	}
}

// =============================================
// |                                           |
// |          Coefficient operations           |
// |                                           |
// =============================================

typedef enum { OP_COPY, OP_ZERO, OP_NEG, OP_ADD, OP_SUB, OP_AUTOMORPHISM, OP_ROTATE, NB_OPS } Op;

static int run_op(const PvdaBackend* be, Op op, const PvdaBivView* res, const PvdaBivView* a, const PvdaBivView* b,
                  int64_t p)
{
	switch (op)
	{
		case OP_COPY:
			return pvda_biv_copy(be, res, a);
		case OP_ZERO:
			return pvda_biv_zero(be, res);
		case OP_NEG:
			return pvda_biv_neg(be, res, a);
		case OP_ADD:
			return pvda_biv_add(be, res, a, b);
		case OP_SUB:
			return pvda_biv_sub(be, res, a, b);
		case OP_AUTOMORPHISM:
			return pvda_biv_automorphism(be, res, a, p);
		default:
			return pvda_biv_rotate(be, res, a, p);
	}
}

/** @brief The same operation on one limb, from its definition. a and b are limbs of zeros if they are missing. */
static void run_op_naive(Op op, uint64_t nn, int64_t* res, const int64_t* a, const int64_t* b, int64_t p)
{
	for (uint64_t i = 0; i < nn; ++i)
	{
		// Exponent of the image of X^i, in [0, 2 nn)
		uint64_t e = i;
		if (op == OP_AUTOMORPHISM) e = (i * (uint64_t)p) % (2 * nn);
		if (op == OP_ROTATE) e = (i + (uint64_t)p) % (2 * nn);
		int64_t v = a[i];
		if (op == OP_ZERO) v = 0;
		if (op == OP_NEG) v = -v;
		if (op == OP_ADD) v += b[i];
		if (op == OP_SUB) v -= b[i];
		res[e % nn] = e < nn ? v : -v;
	}
}

/** @brief A view of random limbs of the memory of mem. */
static PvdaBivView rand_view(const PvdaBiv* mem)
{
	PvdaBivView v   = mem->v;
	uint64_t total  = mem->v.nb_limbs * v.nn;
	uint64_t stride = pvda_test_rand_range(1, 3) * v.nn;
	// Half of the strides are not a multiple of the ring dimension
	if (pvda_test_rand_range(0, 1)) stride = pvda_test_rand_range(v.nn, 3 * v.nn);
	uint64_t gap    = stride - v.nn;
	uint64_t offset = pvda_test_rand_range(0, gap < total - v.nn ? gap : total - v.nn);
	v.nb_limbs      = pvda_test_rand_range(1, (total - v.nn - offset) / stride + 1);
	v.stride        = (int64_t)stride;
	v.ptr += offset;
	return v;
}

/** @brief Limb i of v in a host copy of the memory of mem. */
static int64_t* host_limb(int64_t* host, const PvdaBiv* mem, const PvdaBivView* v, uint64_t i)
{
	return host + (v->ptr - mem->v.ptr) + (int64_t)i * v->stride;
}

// Every operation gives the result of its definition and writes nothing outside of its output, for any sizes,
// strides, and output equal to an input
PVDA_TEST(biv_properties, operations_match_their_definition)
{
	for (int t = 0; t < 4 * DRAWS; ++t)
	{
		const uint64_t nn    = pvda_test_rand_pow2(1, 6);
		const uint64_t limbs = pvda_test_rand_range(3, 9);
		const uint64_t size  = limbs * nn;
		PvdaBackend* be      = pvda_test_backend(nn);
		PvdaBiv* mem[3];
		int64_t* host[3];
		for (int i = 0; i < 3; ++i)
		{
			mem[i]  = pvda_biv_new(be, limbs, 20);
			host[i] = malloc(size * sizeof(int64_t));
			PVDA_ASSERT(mem[i] && host[i]);
			ASSERT_OK(pvda_biv_sample_uniform_pow2(be, pvda_test_rng(), &mem[i]->v, 62));
			ASSERT_OK(pvda_biv_store(be, host[i], &mem[i]->v));
		}
		PvdaBivView a = rand_view(mem[0]), b = rand_view(mem[1]), res = rand_view(mem[2]);
		int out = 2;
		switch (pvda_test_rand_range(0, 3))
		{
			case 0:
				res = a;
				out = 0;
				break;
			case 1:
				res = b;
				out = 1;
				break;
			default:
				break;
		}
		Op op     = (Op)(t % NB_OPS);
		int64_t p = (int64_t)pvda_test_rand_range(0, 8 * nn) - (int64_t)(4 * nn);
		if (op == OP_AUTOMORPHISM) p |= 1;

		int64_t* expected = malloc(size * sizeof(int64_t));
		int64_t* zero     = calloc(nn, sizeof(int64_t));
		int64_t* got      = malloc(size * sizeof(int64_t));
		PVDA_ASSERT(expected && zero && got);
		memcpy(expected, host[out], size * sizeof(int64_t));
		for (uint64_t i = 0; i < res.nb_limbs; ++i)
			run_op_naive(op, nn, host_limb(expected, mem[out], &res, i),
			             i < a.nb_limbs ? host_limb(host[0], mem[0], &a, i) : zero,
			             i < b.nb_limbs ? host_limb(host[1], mem[1], &b, i) : zero, p);

		ASSERT_OK(run_op(be, op, &res, &a, &b, p));
		ASSERT_OK(pvda_biv_store(be, got, &mem[out]->v));
		PVDA_ASSERT_MSG(memcmp(got, expected, size * sizeof(int64_t)) == 0,
		                "op %d, nn %d, limbs %d = %d, %d, output %d, p %d", (int)op, (int)nn, (int)res.nb_limbs,
		                (int)a.nb_limbs, (int)b.nb_limbs, out, (int)p);

		free(got);
		free(zero);
		free(expected);
		for (int i = 0; i < 3; ++i)
		{
			free(host[i]);
			pvda_biv_free(mem[i]);
		}
		pvda_backend_free(be);
	}
}

PVDA_TEST(biv_properties, automorphisms_and_rotations_compose)
{
	for (int t = 0; t < DRAWS; ++t)
	{
		const uint64_t nn = pvda_test_rand_pow2(1, 8);
		PvdaBackend* be   = pvda_test_backend(nn);
		PvdaBiv* a        = new_normalized(be, 2, 30);
		PvdaBiv* x        = pvda_biv_new(be, 2, 30);
		PvdaBiv* y        = pvda_biv_new(be, 2, 30);
		PvdaBiv* zero     = pvda_biv_new(be, 2, 30);
		const size_t n    = 2 * nn * sizeof(int64_t);
		int64_t* hx       = malloc(n);
		int64_t* hy       = malloc(n);
		PVDA_ASSERT(x && y && zero && hx && hy);
		int64_t p = (int64_t)pvda_test_rand_range(0, 2 * nn - 1) | 1;
		int64_t q = (int64_t)pvda_test_rand_range(0, 2 * nn - 1) | 1;
		int64_t r = (int64_t)pvda_test_rand_range(0, 2 * nn - 1);
		int64_t s = (int64_t)pvda_test_rand_range(0, 2 * nn - 1);

		// (a(X^q))(X^p) = a(X^pq)
		ASSERT_OK(pvda_biv_automorphism(be, &x->v, &a->v, q));
		ASSERT_OK(pvda_biv_automorphism(be, &x->v, &x->v, p));
		ASSERT_OK(pvda_biv_automorphism(be, &y->v, &a->v, p * q));
		ASSERT_OK(pvda_biv_store(be, hx, &x->v));
		ASSERT_OK(pvda_biv_store(be, hy, &y->v));
		PVDA_ASSERT(memcmp(hx, hy, n) == 0);

		// (X^r · a)(X^p) = X^(rp) · a(X^p)
		ASSERT_OK(pvda_biv_rotate(be, &x->v, &a->v, r));
		ASSERT_OK(pvda_biv_automorphism(be, &x->v, &x->v, p));
		ASSERT_OK(pvda_biv_automorphism(be, &y->v, &a->v, p));
		ASSERT_OK(pvda_biv_rotate(be, &y->v, &y->v, r * p));
		ASSERT_OK(pvda_biv_store(be, hx, &x->v));
		ASSERT_OK(pvda_biv_store(be, hy, &y->v));
		PVDA_ASSERT(memcmp(hx, hy, n) == 0);

		// X^s · X^r · a = X^(r+s) · a, and X^nn = -1
		ASSERT_OK(pvda_biv_rotate(be, &x->v, &a->v, r));
		ASSERT_OK(pvda_biv_rotate(be, &x->v, &x->v, s));
		ASSERT_OK(pvda_biv_rotate(be, &y->v, &a->v, r + s + (int64_t)nn));
		ASSERT_OK(pvda_biv_add(be, &x->v, &x->v, &y->v));
		ASSERT_OK(pvda_biv_store(be, hx, &x->v));
		ASSERT_OK(pvda_biv_store(be, hy, &zero->v));
		PVDA_ASSERT(memcmp(hx, hy, n) == 0);

		free(hy);
		free(hx);
		pvda_biv_free(zero);
		pvda_biv_free(y);
		pvda_biv_free(x);
		pvda_biv_free(a);
		pvda_backend_free(be);
	}
}

PVDA_TEST(biv_properties, normalize_keeps_the_value)
{
	for (int t = 0; t < DRAWS; ++t)
	{
		const uint64_t nn   = pvda_test_rand_pow2(1, 6);
		const uint64_t base = pvda_test_rand_range(1, 62);
		const uint64_t la   = pvda_test_rand_range(1, 8);
		const uint64_t lr   = pvda_test_rand_range(1, 8);
		const uint64_t bits = base * (la > lr ? la : lr);
		PvdaBackend* be     = pvda_test_backend(nn);
		PvdaBiv* a          = pvda_biv_new(be, la, base);
		PvdaBiv* r          = pvda_biv_new(be, lr, base);
		PvdaBiv* again      = pvda_biv_new(be, lr, base);
		int64_t* hr         = malloc(lr * nn * sizeof(int64_t));
		int64_t* ha         = malloc(lr * nn * sizeof(int64_t));
		PVDA_ASSERT(a && r && again && hr && ha);
		ASSERT_OK(pvda_biv_sample_uniform_pow2(be, pvda_test_rng(), &a->v, pvda_test_rand_range(1, 62)));
		ASSERT_OK(pvda_biv_normalize(be, &r->v, &a->v));

		ASSERT_OK(pvda_biv_store(be, hr, &r->v));
		const int64_t half = INT64_C(1) << (base - 1);
		for (uint64_t i = 0; i < lr * nn; ++i) PVDA_ASSERT(PVDA_GE(i64, hr[i], -half) && PVDA_LT(i64, hr[i], half));

		// Modulo 1, exactly if every limb of a has one in the result, up to one unit of the last limb otherwise
		PvdaZnxMp* va = new_value(be, &a->v, bits);
		PvdaZnxMp* vr = new_value(be, &r->v, bits);
		if (lr >= la)
			assert_near_mod(va, vr, bits, 0);
		else if (base * (la - lr) <= 62)
			assert_near_mod(va, vr, bits, UINT64_C(1) << (base * (la - lr)));

		ASSERT_OK(pvda_biv_normalize(be, &again->v, &r->v));
		ASSERT_OK(pvda_biv_store(be, ha, &again->v));
		PVDA_ASSERT(memcmp(ha, hr, lr * nn * sizeof(int64_t)) == 0);

		pvda_znx_mp_free(vr);
		pvda_znx_mp_free(va);
		free(ha);
		free(hr);
		pvda_biv_free(again);
		pvda_biv_free(r);
		pvda_biv_free(a);
		pvda_backend_free(be);
	}
}

// =============================================
// |                                           |
// |                Conversions                |
// |                                           |
// =============================================

PVDA_TEST(conversion_properties, znx_mp_round_trips)
{
	for (int t = 0; t < DRAWS; ++t)
	{
		const uint64_t nn   = pvda_test_rand_pow2(1, 6);
		const uint64_t base = pvda_test_rand_range(1, 62);
		PvdaBackend* be     = pvda_test_backend(nn);

		// From words on the torus, with enough limbs to hold every bit
		const uint64_t nw = pvda_test_rand_range(1, 4);
		PvdaZnxMp* m      = pvda_znx_mp_new(nn, nw);
		PvdaZnxMp* back   = pvda_znx_mp_new(nn, nw);
		PvdaBiv* x        = pvda_biv_new(be, (64 * nw + base - 1) / base + pvda_test_rand_range(0, 1), base);
		PVDA_ASSERT(m && back && x);
		ASSERT_OK(pvda_znx_mp_sample_uniform(pvda_test_rng(), m));
		ASSERT_OK(pvda_znx_mp_to_biv(be, &x->v, m, (int64_t)(64 * nw)));
		ASSERT_OK(pvda_biv_to_znx_mp(be, back, &x->v, (int64_t)(64 * nw)));
		PVDA_ASSERT_MSG(memcmp(back->ptr, m->ptr, nn * nw * sizeof(uint64_t)) == 0, "base %d, words %d", (int)base,
		                (int)nw);

		// From normalized limbs, which represent each value modulo 1 in a single way
		const uint64_t l = pvda_test_rand_range(1, 6);
		PvdaBiv* a       = new_normalized(be, l, base);
		PvdaBiv* b       = pvda_biv_new(be, l, base);
		int64_t* ha      = malloc(l * nn * sizeof(int64_t));
		int64_t* hb      = malloc(l * nn * sizeof(int64_t));
		PVDA_ASSERT(b && ha && hb);
		PvdaZnxMp* v = new_value(be, &a->v, base * l);
		ASSERT_OK(pvda_znx_mp_to_biv(be, &b->v, v, (int64_t)(base * l)));
		ASSERT_OK(pvda_biv_store(be, ha, &a->v));
		ASSERT_OK(pvda_biv_store(be, hb, &b->v));
		PVDA_ASSERT_MSG(memcmp(ha, hb, l * nn * sizeof(int64_t)) == 0, "base %d, limbs %d", (int)base, (int)l);

		free(hb);
		free(ha);
		pvda_znx_mp_free(v);
		pvda_biv_free(b);
		pvda_biv_free(a);
		pvda_biv_free(x);
		pvda_znx_mp_free(back);
		pvda_znx_mp_free(m);
		pvda_backend_free(be);
	}
}

PVDA_TEST(conversion_properties, univariate_round_trips)
{
	for (int t = 0; t < DRAWS; ++t)
	{
		const uint64_t nn   = pvda_test_rand_pow2(1, 6);
		const uint64_t base = pvda_test_rand_range(1, 62);
		const uint64_t l    = pvda_test_rand_range(1, 10);
		const uint64_t bits = base * l;
		PvdaBackend* be     = pvda_test_backend(nn);
		PvdaBiv* x          = pvda_biv_new(be, l, base);
		PvdaTnx* a          = pvda_tnx_new(nn);
		PvdaTnx* b          = pvda_tnx_new(nn);
		PvdaRnx* u          = pvda_rnx_new(nn);
		PvdaRnx* w          = pvda_rnx_new(nn);
		PvdaZnx* z          = pvda_znx_new(nn);
		PVDA_ASSERT(x && a && b && u && w && z);

		// TnX: the lowest bit is dropped, and the bits below the last limb are rounded
		ASSERT_OK(pvda_tnx_sample_uniform(pvda_test_rng(), a));
		ASSERT_OK(pvda_tnx_to_biv(be, &x->v, a, 0));
		ASSERT_OK(pvda_biv_to_tnx(be, b, &x->v, 0));
		uint64_t max_err = 1;
		if (bits < 63)
			max_err += (uint64_t)ldexp(ldexp(1.0, (int)base - 1) / (ldexp(1.0, (int)base) - 1), 64 - (int)bits);
		for (uint64_t i = 0; i < nn; ++i)
			PVDA_ASSERT_MSG(PVDA_LE(u64, pvdai_tnx_get_torus_distance(a->ptr[i], b->ptr[i]), max_err),
			                "base %d, limbs %d", (int)base, (int)l);

		// RnX: exact for values that fit in the limbs and in a double
		const uint64_t exact = bits < 50 ? bits : 50;
		ASSERT_OK(pvda_znx_sample_uniform_pow2(pvda_test_rng(), z, exact));
		for (uint64_t i = 0; i < nn; ++i) u->ptr[i] = ldexp((double)z->ptr[i], -(int)exact);
		ASSERT_OK(pvda_rnx_to_biv(be, &x->v, u, 0));
		ASSERT_OK(pvda_biv_to_rnx(be, w, &x->v, 0));
		for (uint64_t i = 0; i < nn; ++i)
			PVDA_ASSERT_MSG(PVDA_EQ(dbl, pvdai_rnx_get_torus_distance(u->ptr[i], w->ptr[i]), 0.0), "base %d, limbs %d",
			                (int)base, (int)l);

		// ZnX: m / 2^offset, exact modulo 2^offset if the limbs reach that precision
		const uint64_t offset = pvda_test_rand_range(1, bits);
		ASSERT_OK(pvda_znx_sample_uniform_pow2(pvda_test_rng(), z, pvda_test_rand_range(1, 62)));
		ASSERT_OK(pvda_znx_to_biv(be, &x->v, z, (int64_t)offset));
		PvdaZnxMp* got      = new_value(be, &x->v, offset);
		PvdaZnxMp* expected = pvda_znx_mp_new(nn, got->nb_words);
		PVDA_ASSERT(expected != NULL);
		ASSERT_OK(pvda_znx_to_znx_mp(expected, z));
		assert_near_mod(got, expected, offset, 0);

		pvda_znx_mp_free(expected);
		pvda_znx_mp_free(got);
		pvda_znx_free(z);
		pvda_rnx_free(w);
		pvda_rnx_free(u);
		pvda_tnx_free(b);
		pvda_tnx_free(a);
		pvda_biv_free(x);
		pvda_backend_free(be);
	}
}

// The conversions to TnX and RnX agree with the exact one to ZnXMp for any offset
/** @brief A uniform coefficient, or one at or next to a power of two, 0 or -1/2. */
static uint64_t rand_extreme(void)
{
	const uint64_t power = UINT64_C(1) << pvda_test_rand_range(0, 63);
	switch (pvda_test_rand_range(0, 7))
	{
		case 0:
			return power;
		case 1:
			return power - 1;
		case 2:
			return 0 - power;
		case 3:
			return 1 - power;
		default:
			return pvda_test_rand64();
	}
}

/**
 * @brief Asserts that the limbs of x are the balanced decomposition of a / 2^denom mod 1, rounded below the last limb.
 * @pre denom <= bits of x + 62
 */
static void assert_decomposes(const PvdaBackend* be, const PvdaBivView* x, const PvdaZnx* a, int64_t denom)
{
	const uint64_t bits   = x->log2_base * x->nb_limbs;
	const uint64_t scale  = denom > (int64_t)bits ? (uint64_t)denom : bits;
	PvdaZnxMp* got        = new_value(be, x, scale);
	PvdaZnxMp* expected   = pvda_znx_mp_new(a->nn, got->nb_words);
	int64_t* limbs        = malloc(x->nb_limbs * x->nn * sizeof(int64_t));
	const uint64_t nw     = got->nb_words;
	const double rounding = ldexp(1.0, (int)x->log2_base - 1) / (ldexp(1.0, (int)x->log2_base) - 1);
	PVDA_ASSERT(expected && limbs);

	// expected = a · 2^(scale - denom), 0 mod 1 if denom <= 0
	const uint64_t word = (uint64_t)((int64_t)scale - denom) / 64, shift = (uint64_t)((int64_t)scale - denom) % 64;
	for (uint64_t i = 0; i < a->nn && denom > 0; ++i)
		for (uint64_t w = word; w < nw; ++w)
		{
			const uint64_t sign       = a->ptr[i] < 0 ? UINT64_MAX : 0;
			const uint64_t low        = w == word ? 0 : w == word + 1 ? (uint64_t)a->ptr[i] : sign;
			const uint64_t high       = w == word ? (uint64_t)a->ptr[i] : sign;
			expected->ptr[i * nw + w] = shift ? high << shift | low >> (64 - shift) : high;
		}
	assert_near_mod(got, expected, scale, scale > bits ? (uint64_t)ldexp(rounding, (int)(scale - bits)) + 1 : 0);

	ASSERT_OK(pvda_biv_store(be, limbs, x));
	const int64_t half = INT64_C(1) << (x->log2_base - 1);
	for (uint64_t i = 0; i < x->nb_limbs * x->nn; ++i) PVDA_ASSERT(limbs[i] >= -half && limbs[i] <= half);
	free(limbs);
	pvda_znx_mp_free(expected);
	pvda_znx_mp_free(got);
}

PVDA_TEST(conversion_properties, decompositions_round_the_exact_value)
{
	for (int t = 0; t < 4 * DRAWS; ++t)
	{
		const uint64_t nn   = pvda_test_rand_pow2(1, 6);
		const uint64_t base = pvda_test_rand_range(1, 63);
		const uint64_t l    = pvda_test_rand_range(1, 200 / base + 2);
		const int64_t bits  = (int64_t)(base * l);
		PvdaBackend* be     = pvda_test_backend(nn);
		PvdaBiv* x          = pvda_biv_new(be, l, base);
		PvdaTnx* a          = pvda_tnx_new(nn);
		PvdaRnx* u          = pvda_rnx_new(nn);
		PvdaZnx* z          = pvda_znx_new(nn);
		PVDA_ASSERT(x && a && u && z);

		// TnX: a multiple of 2^-63 once the lowest bit is dropped
		int64_t offset = (int64_t)pvda_test_rand_range(0, (uint64_t)bits + 69) - 70;
		for (uint64_t i = 0; i < nn; ++i)
		{
			a->ptr[i] = rand_extreme();
			z->ptr[i] = (int64_t)a->ptr[i] / 2;
		}
		ASSERT_OK(pvda_tnx_to_biv(be, &x->v, a, offset));
		assert_decomposes(be, &x->v, z, 63 + offset);

		// ZnX, in (-2^62, 2^62)
		offset = (int64_t)pvda_test_rand_range(1, (uint64_t)bits + 62);
		for (uint64_t i = 0; i < nn; ++i)
			if (z->ptr[i] == -(INT64_C(1) << 62)) z->ptr[i]++;
		ASSERT_OK(pvda_znx_to_biv(be, &x->v, z, offset));
		assert_decomposes(be, &x->v, z, offset);

		// RnX: integers of 53 bits divided by a power of two
		const int64_t denom = (int64_t)pvda_test_rand_range(0, (uint64_t)bits + 62);
		const int64_t part  = (int64_t)pvda_test_rand_range(0, 100) - 50;
		for (uint64_t i = 0; i < nn; ++i)
		{
			z->ptr[i] = (int64_t)rand_extreme() / (INT64_C(1) << 11);
			u->ptr[i] = ldexp((double)z->ptr[i], -(int)part);
		}
		ASSERT_OK(pvda_rnx_to_biv(be, &x->v, u, denom - part));
		assert_decomposes(be, &x->v, z, denom);

		pvda_znx_free(z);
		pvda_rnx_free(u);
		pvda_tnx_free(a);
		pvda_biv_free(x);
		pvda_backend_free(be);
	}
}

PVDA_TEST(conversion_properties, offsets_agree_with_the_exact_conversion)
{
	for (int t = 0; t < DRAWS; ++t)
	{
		const uint64_t nn   = pvda_test_rand_pow2(1, 6);
		const uint64_t base = pvda_test_rand_range(1, 62);
		const uint64_t l    = pvda_test_rand_range(1, 200 / base + 2);
		const int64_t shift = (int64_t)pvda_test_rand_range(0, 2 * base * l) - (int64_t)(base * l / 2);
		PvdaBackend* be     = pvda_test_backend(nn);
		PvdaBiv* x          = new_normalized(be, l, base);
		PvdaTnx* a          = pvda_tnx_new(nn);
		PvdaRnx* u          = pvda_rnx_new(nn);
		PvdaZnxMp* exact    = pvda_znx_mp_new(nn, 1);
		PVDA_ASSERT(a && u && exact);
		// Limbs of any size, as the products return them
		const int normalized = pvda_test_rand_range(0, 1) == 0;
		if (!normalized)
			ASSERT_OK(pvda_biv_sample_uniform_pow2(be, pvda_test_rng(), &x->v, pvda_test_rand_range(1, 62)));
		ASSERT_OK(pvda_biv_to_znx_mp(be, exact, &x->v, 64 + shift));

		// One unit of the last place for each limb below 2^-64
		ASSERT_OK(pvda_biv_to_tnx(be, a, &x->v, shift));
		for (uint64_t i = 0; i < nn; ++i)
			PVDA_ASSERT_MSG(PVDA_LE(u64, pvdai_tnx_get_torus_distance(a->ptr[i], exact->ptr[i]), l + 1),
			                "base %d, limbs %d, offset %d", (int)base, (int)l, (int)shift);

		// A double holds the value modulo 1 only if its integer part is small
		ASSERT_OK(pvda_biv_to_rnx(be, u, &x->v, shift));
		if (shift <= 8 && normalized)
			for (uint64_t i = 0; i < nn; ++i)
				PVDA_ASSERT_MSG(PVDA_LE(dbl, pvdai_rnx_get_torus_distance(u->ptr[i], ldexp((double)exact->ptr[i], -64)),
				                        ldexp(1.0, -40)),
				                "base %d, limbs %d, offset %d", (int)base, (int)l, (int)shift);

		pvda_znx_mp_free(exact);
		pvda_rnx_free(u);
		pvda_tnx_free(a);
		pvda_biv_free(x);
		pvda_backend_free(be);
	}
}

// =============================================
// |                                           |
// |                Transforms                 |
// |                                           |
// =============================================

PVDA_TEST(dft_properties, round_trip_and_linearity)
{
	for (int t = 0; t < DRAWS; ++t)
	{
		const uint64_t nn = pvda_test_rand_pow2(1, 8);
		const uint64_t la = pvda_test_rand_range(1, 6);
		const uint64_t lb = pvda_test_rand_range(1, 6);
		const uint64_t lr = pvda_test_rand_range(1, 7);
		PvdaBackend* be   = pvda_test_backend(nn);
		PvdaBiv* a        = pvda_biv_new(be, la, 40);
		PvdaBiv* b        = pvda_biv_new(be, lb, 40);
		PvdaBiv* sum      = pvda_biv_new(be, lr, 40);
		PvdaBiv* got      = pvda_biv_new(be, lr, 40);
		PvdaBivDft* da    = pvda_biv_dft_new(be, la);
		PvdaBivDft* db    = pvda_biv_dft_new(be, lb);
		PvdaBivDft* dr    = pvda_biv_dft_new(be, lr);
		int64_t* hs       = malloc(lr * nn * sizeof(int64_t));
		int64_t* hg       = malloc(lr * nn * sizeof(int64_t));
		PVDA_ASSERT(a && b && sum && got && da && db && dr && hs && hg);
		ASSERT_OK(pvda_biv_sample_uniform_pow2(be, pvda_test_rng(), &a->v, 40));
		ASSERT_OK(pvda_biv_sample_uniform_pow2(be, pvda_test_rng(), &b->v, 40));
		ASSERT_OK(pvda_biv_coef_to_dft(be, da, &a->v, la));
		ASSERT_OK(pvda_biv_coef_to_dft(be, db, &b->v, lb));

		ASSERT_OK(pvda_biv_dft_to_coef(be, &got->v, da, la));
		ASSERT_OK(pvda_biv_copy(be, &sum->v, &a->v));
		ASSERT_OK(pvda_biv_store(be, hs, &sum->v));
		ASSERT_OK(pvda_biv_store(be, hg, &got->v));
		PVDA_ASSERT(memcmp(hs, hg, lr * nn * sizeof(int64_t)) == 0);

		ASSERT_OK(pvdai_biv_dft_add(be, dr, lr, da, la, db, lb));
		ASSERT_OK(pvda_biv_dft_to_coef(be, &got->v, dr, lr));
		ASSERT_OK(pvda_biv_add(be, &sum->v, &a->v, &b->v));
		ASSERT_OK(pvda_biv_store(be, hs, &sum->v));
		ASSERT_OK(pvda_biv_store(be, hg, &got->v));
		PVDA_ASSERT_MSG(memcmp(hs, hg, lr * nn * sizeof(int64_t)) == 0, "limbs %d = %d + %d", (int)lr, (int)la,
		                (int)lb);

		free(hg);
		free(hs);
		pvda_biv_dft_free(be, dr);
		pvda_biv_dft_free(be, db);
		pvda_biv_dft_free(be, da);
		pvda_biv_free(got);
		pvda_biv_free(sum);
		pvda_biv_free(b);
		pvda_biv_free(a);
		pvda_backend_free(be);
	}
}
