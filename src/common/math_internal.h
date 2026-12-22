#ifndef PVDA_COMMON_MATH_INTERNAL_H
#define PVDA_COMMON_MATH_INTERNAL_H

#include <stdint.h>

#ifdef __cplusplus
extern "C" {
#endif

/** @brief pi, as a double (`M_PI` is not part of ISO C). */
#define PVDA_PI 3.14159265358979323846

/**
 * @brief Computes the inverse of x in Z_mod, as a value in [0, mod).
 * Undefined behaviour if x is not coprime with mod
 *
 * x can be any integer (negative, or larger than mod): it is reduced modulo mod first.
 *
 * @param x an input value coprime with mod
 * @param mod The modulus of the ring
 *
 * @returns y such that xy is congruent to 1 modulo mod
 *
 */
uint64_t pvdai_i64_invert_mod(int64_t x, int64_t mod);

/**
 * @brief Computes the distance between two torus elements in \RnX representation
 *
 * In other words, with d = abs((a mod 1) - (b mod 1)), returns min(d, 1 - d), a value in [0, 0.5]
 * Mostly used in tests
 *
 * @param a An element in the torus
 * @param b Another element in the torus
 *
 * @returns The (shortest) distance between the two elements in the torus
 */
double pvdai_rnx_get_torus_distance(double a, double b);

/**
 * @brief Computes the distance between two torus elements in \TnX fixed-point representation
 *
 * In other words, returns min((a - b) mod 2^64, (b - a) mod 2^64)
 * Mostly used in tests
 *
 * @param a An element in the torus (numerator of a fraction with denominator 2^64)
 * @param b Another element in the torus (numerator of a fraction with denominator 2^64)
 *
 * @returns The (shortest) distance between the two elements in the torus, as a numerator over 2^64
 */
uint64_t pvdai_tnx_get_torus_distance(uint64_t a, uint64_t b);

/**
 * @brief ceil(num / step) on uint64_t, for step > 0. Does not overflow.
 *
 */
uint64_t pvdai_u64_div_round_up(uint64_t num, uint64_t step);

/**
 * @brief ceil(num / step) on int32_t for any signs, step != 0.
 *
 */
int32_t pvdai_i32_div_round_up(int32_t num, int32_t step);

/**
 * @brief Returns ceil(log2(num)), with a 0 return value if num == 0.
 *
 * @param num The input number
 * @returns ceil(log_2(num)) or 0 if num == 0
 */
uint64_t pvdai_u64_get_log2_ceil(uint64_t num);

#ifdef __cplusplus
}
#endif

#endif
