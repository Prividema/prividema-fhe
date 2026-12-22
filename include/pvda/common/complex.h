#ifndef PVDA_COMMON_COMPLEX_H
#define PVDA_COMMON_COMPLEX_H

/**
 * @file complex.h
 *
 * @brief Complex numbers as a plain struct.
 *
 * `<complex.h>` is optional in C17 (`__STDC_NO_COMPLEX__`) and is not usable from C++, so the library uses this
 * struct instead. Its layout (two doubles, real part first) is the same as `double _Complex` and `std::complex<double>`.
 */

#ifdef __cplusplus
extern "C" {
#endif

/** @brief A complex number re + i·im. */
typedef struct pvda_complex
{
	double re;  ///< Real part
	double im;  ///< Imaginary part
} PvdaComplex;

#ifdef __cplusplus
}
#endif

#endif
