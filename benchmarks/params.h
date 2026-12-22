#ifndef PARAMS_H
#define PARAMS_H

#include <cmath>
#include <cstdint>

// Core operations
#define NBASE      (1 << 14)
#define KBASE      1
#define KAPPABASE  19
#define NLIMBSBASE (15 * 2)
#define LBASE      NLIMBSBASE / (KBASE + 1)
#define SIGMABITS  4  //bits of sigma in the last limb. Should not affect performance
#define SIGMABASE  (ldexp(1.0, SIGMABITS - (LBASE) * KAPPABASE))
#define SKBITS     3  // bit size of secret key coefficients

/** @brief Sizes of an encoding benchmark. */
struct BmEncodingParams
{
	uint64_t nn;
	uint64_t log2_base;
	uint64_t nb_limbs;
};

/** @brief Sizes of a CMux benchmark, for k = 1. The limbs are per polynomial. */
struct BmCmuxParams
{
	uint64_t nn;
	uint64_t log2_base;
	uint64_t nb_limbs;
	uint64_t nb_levels;  // Limbs of the input of the external product
	double sigma;
};

// Indexed by the argument of the benchmark
static const BmCmuxParams HEBITS_PARAMS[]    = {{1024, 7, 5, 3, ldexp(1.0, -25)}, {2048, 12, 4, 2, ldexp(1.0, -44)}};
static const BmEncodingParams HEFP_PARAMS[]  = {{8192, 19, 11}, {16384, 19, 15}};
static const BmEncodingParams HEINT_PARAMS[] = {{8192, 19, 11}};

#define HEINT_T 65537  // Plaintext modulus

#endif
