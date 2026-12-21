#ifndef PVDA_COMMON_COMPLEX_INTERNAL_H
#define PVDA_COMMON_COMPLEX_INTERNAL_H

// C only: the helpers use compound literals.

#include <math.h>

#include "pvda/common/complex.h"

/** @brief Returns a + b. */
static inline PvdaComplex pvdai_complex_add(PvdaComplex a, PvdaComplex b)
{
	return (PvdaComplex){a.re + b.re, a.im + b.im};
}

/** @brief Returns a - b. */
static inline PvdaComplex pvdai_complex_sub(PvdaComplex a, PvdaComplex b)
{
	return (PvdaComplex){a.re - b.re, a.im - b.im};
}

/** @brief Returns a · b. */
static inline PvdaComplex pvdai_complex_mul(PvdaComplex a, PvdaComplex b)
{
	return (PvdaComplex){a.re * b.re - a.im * b.im, a.re * b.im + a.im * b.re};
}

/** @brief Returns a / s for a real s. */
static inline PvdaComplex pvdai_complex_div_scalar(PvdaComplex a, double s)
{
	return (PvdaComplex){a.re / s, a.im / s};
}

/** @brief Returns exp(i·theta) = cos(theta) + i·sin(theta). */
static inline PvdaComplex pvdai_complex_get_unit(double theta) { return (PvdaComplex){cos(theta), sin(theta)}; }

/** @brief Returns |a|. */
static inline double pvdai_complex_get_abs(PvdaComplex a) { return hypot(a.re, a.im); }

#endif
