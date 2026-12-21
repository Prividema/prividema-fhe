#ifndef PVDA_TYPES_POLY_H
#define PVDA_TYPES_POLY_H

/**
 * @file poly.h
 * @brief Polynomial types shared by the adapter and the polynomial layer.
 *
 * Univariate polynomials (PvdaZnx, PvdaTnx, PvdaRnx, PvdaZnxMp) live in host memory. They hold plaintexts, keys
 * and values read back from the library.
 *
 * Bivariate polynomials hold `nb_limbs` limbs of `nn` signed coefficients, limb `i` being the base-2^log2_base
 * digit of weight 2^(-(i+1)·log2_base). Their memory belongs to a backend. A PvdaBivView describes such memory
 * without owning it, and a PvdaBiv owns it. Only the adapter and the polynomial layer access the coefficients.
 *
 * The DFT and prepared types are opaque and belong to a backend.
 */

#include <stdint.h>

#ifdef __cplusplus
extern "C" {
#endif

typedef struct pvda_backend PvdaBackend;

/** @brief Polynomial in Z[X]/(X^nn + 1), in host memory. */
typedef struct pvda_znx
{
	uint64_t nn;   ///< Number of coefficients
	int64_t* ptr;  ///< The nn coefficients
} PvdaZnx;

/** @brief Polynomial over the torus, each coefficient being a 64-bit fixed-point value in [0, 1), in host memory. */
typedef struct pvda_tnx
{
	uint64_t nn;    ///< Number of coefficients
	uint64_t* ptr;  ///< The nn coefficients, coefficient c representing c·2^-64
} PvdaTnx;

/** @brief Polynomial with real coefficients, in host memory. */
typedef struct pvda_rnx
{
	uint64_t nn;  ///< Number of coefficients
	double* ptr;  ///< The nn coefficients
} PvdaRnx;

/** @brief Polynomial in Z[X]/(X^nn + 1) with multi-word two's complement coefficients, in host memory. */
typedef struct pvda_znx_mp
{
	uint64_t nn;        ///< Number of coefficients
	uint64_t nb_words;  ///< Number of 64-bit words per coefficient, least significant first
	uint64_t* ptr;      ///< The nn · nb_words words, coefficient by coefficient
} PvdaZnxMp;

/**
 * @brief Description of bivariate polynomial memory owned by a backend. A view is never freed.
 *
 * Limb `i` starts at `ptr + i·stride`.
 */
typedef struct pvda_biv_view
{
	const PvdaBackend* backend;  ///< Backend that owns the memory
	uint64_t nn;                 ///< Number of coefficients per limb
	uint64_t nb_limbs;           ///< Number of limbs
	uint64_t log2_base;          ///< Bits per limb
	int64_t stride;              ///< Distance between two limbs, in coefficients
	int64_t* ptr;                ///< First coefficient of limb 0
} PvdaBivView;

/** @brief Bivariate polynomial that owns its memory, freed with pvda_biv_free. Operations take `&biv->v`. */
typedef struct pvda_biv
{
	PvdaBivView v;  ///< The memory, with stride nn
} PvdaBiv;

typedef struct pvda_znx_dft PvdaZnxDft;    ///< Univariate polynomial in the DFT domain
typedef struct pvda_znx_prep PvdaZnxPrep;  ///< Univariate polynomial prepared as the scalar of a product
typedef struct pvda_biv_dft PvdaBivDft;    ///< Bivariate polynomial (limbs) in the DFT domain
typedef struct pvda_biv_prep PvdaBivPrep;  ///< Bivariate polynomial prepared as one row of a matrix product
typedef struct pvda_mat_prep PvdaMatPrep;  ///< Matrix of bivariate polynomials prepared for a matrix product

#ifdef __cplusplus
}
#endif

#endif
