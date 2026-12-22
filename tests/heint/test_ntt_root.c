#include <inttypes.h>
#include <stdint.h>

#include "heint/encoder_private.h"
#include "pvda_test.h"

// base^exp mod m, for m < 2^32
static uint64_t pow_exp_mod(uint64_t base, uint64_t exp, uint64_t m)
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

PVDA_TEST(ntt_root, is_primitive_2nth_root)
{
	uint64_t nn   = 16;
	uint64_t ps[] = {97, 3329, 12289, 8380417};

	for (size_t i = 0; i < sizeof(ps) / sizeof(ps[0]); ++i)
	{
		uint64_t root = pvdai_ntt_get_root(nn, ps[i]);
		PVDA_ASSERT_MSG(PVDA_EQ(u64, pow_exp_mod(root, nn, ps[i]), ps[i] - 1), "Error with root %" PRIu64, root);
		PVDA_ASSERT(PVDA_EQ(u64, pow_exp_mod(root, 2 * nn, ps[i]), 1));
	}
}

PVDA_TEST(ntt_root, rejects_modulus_without_root)
{
	// 2N = 32 does not divide t - 1
	PVDA_ASSERT(PVDA_EQ(u64, pvdai_ntt_get_root(16, 19), 0));
	PVDA_ASSERT(PVDA_EQ(u64, pvdai_ntt_get_root(16, 2), 0));
	// 2N = 8 divides 9 - 1, but no element modulo 9 has order 8
	PVDA_ASSERT(PVDA_EQ(u64, pvdai_ntt_get_root(4, 9), 0));
}
