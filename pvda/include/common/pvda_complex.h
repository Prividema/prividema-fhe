#ifndef PVDA_COMMON_PVDA_COMPLEX_H
#define PVDA_COMMON_PVDA_COMPLEX_H

/**
 * @file pvda_complex.h
 *
 * @brief Complex numbers as a plain struct.
 *
 * `<complex.h>` is optional in C17 (`__STDC_NO_COMPLEX__`) and is not usable from C++, so the library uses this
 * struct instead. Its layout (two doubles, real part first) is the same as `double _Complex` and `std::complex<double>`.
 */

#include <math.h>

#ifdef __cplusplus
extern "C" {
#endif

/** @brief A complex number re + i·im. */
typedef struct
{
	double re;  ///< Real part
	double im;  ///< Imaginary part
} PvdaComplex;

/** @brief Returns re + i·im. */
static inline PvdaComplex pvda_complex(double re, double im)
{
	PvdaComplex z = {re, im};
	return z;
}

/** @brief Returns a + b. */
static inline PvdaComplex pvda_complex_add(PvdaComplex a, PvdaComplex b)
{
	return pvda_complex(a.re + b.re, a.im + b.im);
}

/** @brief Returns a - b. */
static inline PvdaComplex pvda_complex_sub(PvdaComplex a, PvdaComplex b)
{
	return pvda_complex(a.re - b.re, a.im - b.im);
}

/** @brief Returns a · b. */
static inline PvdaComplex pvda_complex_mul(PvdaComplex a, PvdaComplex b)
{
	return pvda_complex(a.re * b.re - a.im * b.im, a.re * b.im + a.im * b.re);
}

/** @brief Returns a / s for a real s. */
static inline PvdaComplex pvda_complex_div_real(PvdaComplex a, double s) { return pvda_complex(a.re / s, a.im / s); }

/** @brief Returns exp(i·theta) = cos(theta) + i·sin(theta). */
static inline PvdaComplex pvda_complex_expi(double theta) { return pvda_complex(cos(theta), sin(theta)); }

/** @brief Returns |a|. */
static inline double pvda_complex_abs(PvdaComplex a) { return hypot(a.re, a.im); }

#ifdef __cplusplus
}
#endif

#endif
