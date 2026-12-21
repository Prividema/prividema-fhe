#include <math.h>
#include <stdint.h>

#include "common/compat_internal.h"
#include "common/math_internal.h"

uint64_t pvdai_i64_invert_mod(int64_t x, int64_t mod)
{
	// Extended Euclidean algorithm
	// See https://en.wikipedia.org/wiki/Extended_Euclidean_algorithm#Computing_multiplicative_inverses_in_modular_structures
	// for reference
	int64_t r, t, r_new, t_new;
	// Reduce x into [0, mod) first: the loop below assumes non-negative remainders
	x %= mod;
	if (x < 0) x += mod;

	t     = 0;
	r     = mod;
	t_new = 1;
	r_new = x;

	while (r_new)
	{
		uint64_t q = r / r_new;

		uint64_t t_tmp = t - q * t_new;
		t              = t_new;
		t_new          = t_tmp;

		uint64_t r_tmp = r - q * r_new;
		r              = r_new;
		r_new          = r_tmp;
	}

	if (t < 0) t += mod;
	return t;
}

double pvdai_rnx_get_torus_distance(double a, double b)
{
	a -= floor(a);
	b -= floor(b);
	if (a > b)
	{
		return fmin(a - b, (b + 1) - a);
	}
	return fmin(b - a, (a + 1) - b);
}

uint64_t pvdai_tnx_get_torus_distance(uint64_t a, uint64_t b) { return a - b > b - a ? b - a : a - b; }

// Written as quotient + (remainder != 0) so that it cannot overflow (num + div - 1 would for num close to the max)
uint64_t pvdai_u64_div_round_up(uint64_t num, uint64_t div) { return num / div + (num % div != 0); }

int32_t pvdai_i32_div_round_up(int32_t num, int32_t div)
{
	// C division truncates towards 0: it already rounds up when the exact quotient is negative
	int32_t q = num / div;
	if (num % div != 0 && ((num < 0) == (div < 0))) ++q;
	return q;
}
uint64_t pvdai_u64_get_log2_ceil(uint64_t num) { return num <= 1 ? 0 : 64 - pvdai_u64_count_leading_zeros(num - 1); }
