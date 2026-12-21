#include <stdint.h>

#include "adapter/backend_internal.h"

// base^exp mod m, for m < 2^32
static uint64_t pow_mod(uint64_t base, uint64_t exp, uint64_t m)
{
	uint64_t ans  = 1 % m;
	uint64_t mult = base % m;
	while (exp > 0)
	{
		if (exp & 1) ans = (ans * mult) % m;
		exp  = exp / 2;
		mult = (mult * mult) % m;
	}
	return ans;
}

uint64_t pvdai_ntt_get_root(uint64_t nn, uint64_t t)
{
	if (nn == 0 || t < 3 || (t - 1) % (2 * nn) != 0) return 0;
	for (uint64_t c = 2; c < t; ++c)
	{
		uint64_t g = pow_mod(c, (t - 1) / (2 * nn), t);
		if (pow_mod(g, nn, t) == t - 1) return g;
	}
	return 0;
}
