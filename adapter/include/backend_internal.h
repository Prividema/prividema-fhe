#ifndef PVDA_BACKEND_INTERNAL_H
#define PVDA_BACKEND_INTERNAL_H

#include <stddef.h>
#include <stdint.h>

#include "backend.h"
#include "pvda/common/scratch.h"
#include "pvda_types.h"
#include "rng.h"

#ifdef __cplusplus
extern "C" {
#endif

/**
 * @file backend_internal.h
 *
 * @brief Arithmetic of the adapter: the operations the library delegates to a backend.
 *
 * These functions are internal to the library. Each one checks the arguments that do not depend on the
 * implementation, then dispatches to the implementation of the backend.
 *
 * Contract between the library and a backend:
 * - Coefficient domain: library-side data crosses the boundary as is. A PolyUnivZnx is N contiguous int64_t
 *   coefficients, N being the ring dimension of the backend. A PolyBiv is nb_limbs polynomials of \ZnX, limb i
 *   starting at ptr + i * stride, and its nn must equal N (the function returns -1 otherwise).
 * - Transform domains: BE_PolyUnivZnxDFT and BE_PolyBivDFT (DFT), BE_PolyUnivSvpPrep, BE_PolyBivVmpPrep and
 *   BE_PolyMatVmpPrep (prepared operands) are opaque. Only the backend reads or writes them, in its own layout. Their
 *   number of polynomials is passed next to them.
 * - Normalization: only pvdai_biv_normalize propagates carries. The other functions work limb by limb, without carry
 *   propagation. Conversions out of a transform domain round to the nearest int64_t.
 * - Ring dimension: a backend may not support every operation for every ring dimension. An unsupported one returns -1.
 * - Sizes: in the limb-wise operations (add, sub, neg, rotate, automorphism, DFT conversions and products), the
 *   missing limbs of an input are read as zero, output limbs beyond the result are set to zero, and input limbs
 *   beyond the output are ignored.
 * - Aliasing: the output may be the same object as an input (same pointer, size and stride), except in the
 *   vector-matrix products (`_vmp`). Partial overlap is undefined.
 * - Scratch: a function with a PvdaScratch* argument takes its temporary memory from it, or allocates it when the
 *   argument is NULL. Its `_scratch_bytes` query returns the size it takes.
 * - Errors: the functions returning an int return 0 on success and -1 on failure.
 */

/**
 * @brief Returns the RNG of a backend, used by key generation, encryption and sampling.
 */
PvdaRng* pvdai_backend_get_rng(const PvdaBackend* module);

// =============================================
// |                                           |
// |              Number theory                |
// |                                           |
// =============================================

/**
 * @brief Finds a primitive 2N-th root of unity modulo t.
 *
 * The root is the first g = c^((t - 1) / 2N), for c = 2, 3, ..., such that g^N = -1 mod t.
 *
 * @pre nn is a power of two, t < 2^32
 *
 * @return The root, or 0 if nn is 0, if 2N does not divide t - 1, or if no candidate gives a root.
 */
uint64_t pvdai_ntt_get_root(uint64_t nn, uint64_t t);

// =============================================
// |                                           |
// |              BE_PolyUnivZnxDFT            |
// |                                           |
// =============================================

/** @brief Allocates a univariate DFT polynomial. @return NULL on failure. */
BE_PolyUnivZnxDFT* pvdai_univ_dft_new(const PvdaBackend* module);

/** @brief Frees a univariate DFT polynomial. Accepts NULL. */
void pvdai_univ_dft_free(const PvdaBackend* module, BE_PolyUnivZnxDFT* a);

/** @brief res = DFT(a). */
int pvdai_univ_coef_to_dft(const PvdaBackend* module, BE_PolyUnivZnxDFT* res, const PolyUnivZnx* a);

size_t pvdai_univ_dft_to_coef_scratch_bytes(const PvdaBackend* module);

/** @brief res = DFT^-1(a), not normalized. */
int pvdai_univ_dft_to_coef(const PvdaBackend* module, PolyUnivZnx* res, const BE_PolyUnivZnxDFT* a,
                           PvdaScratch* scratch);

/**
 * @brief View of a univariate DFT polynomial as a one-polynomial bivariate DFT. Does not allocate or copy.
 *
 * The view is valid as long as a is, and must not be freed.
 */
BE_PolyBivDFT* pvdai_univ_dft_view(const PvdaBackend* module, BE_PolyUnivZnxDFT* a);

/** @brief Const version of pvdai_univ_dft_view. */
const BE_PolyBivDFT* pvdai_univ_dft_view_const(const PvdaBackend* module, const BE_PolyUnivZnxDFT* a);

// =============================================
// |                                           |
// |             BE_PolyUnivSvpPrep            |
// |                                           |
// =============================================

/** @brief Allocates a univariate polynomial prepared for scalar-vector products. @return NULL on failure. */
BE_PolyUnivSvpPrep* pvdai_univ_prep_new(const PvdaBackend* module);

/** @brief Frees a prepared univariate polynomial. Accepts NULL. */
void pvdai_univ_prep_free(const PvdaBackend* module, BE_PolyUnivSvpPrep* a);

/** @brief Prepares a for scalar-vector products. */
int pvdai_univ_coef_to_prep(const PvdaBackend* module, BE_PolyUnivSvpPrep* res, const PolyUnivZnx* a);

// =============================================
// |                                           |
// |                BE_PolyBivDFT              |
// |                                           |
// =============================================

/** @brief Allocates a vector of size DFT polynomials. @return NULL on failure. */
BE_PolyBivDFT* pvdai_biv_dft_new(const PvdaBackend* module, uint64_t size);

/** @brief Frees a vector of DFT polynomials. Accepts NULL. */
void pvdai_biv_dft_free(const PvdaBackend* module, BE_PolyBivDFT* a);

/** @brief DFT of the a->nb_limbs polynomials of a into the res_size DFT polynomials of res. */
int pvdai_biv_coef_to_dft(const PvdaBackend* module, BE_PolyBivDFT* res, uint64_t res_size, const PolyBiv* a);

size_t pvdai_biv_dft_to_coef_scratch_bytes(const PvdaBackend* module);

/**
 * @brief Inverse DFT of the a_size DFT polynomials of a into the res->nb_limbs limbs of res, not normalized.
 *
 * @pre res->stride == res->nn (returns -1 otherwise)
 */
int pvdai_biv_dft_to_coef(const PvdaBackend* module, PolyBiv* res, const BE_PolyBivDFT* a, uint64_t a_size,
                          PvdaScratch* scratch);

/**
 * @brief View of a DFT vector starting at its offset'th DFT polynomial. Does not allocate or copy.
 *
 * The view is valid as long as a is, must not be freed, and holds the DFT polynomials offset, offset + 1, ... of a.
 * DFT vectors have no stride. In a GLWE DFT, limb i of element j is at index i * (k + 1) + j, as in the coefficient
 * domain, so a view at offset i * (k + 1) gives limb i of all k + 1 elements. All the limbs of one element are
 * strided and cannot be viewed this way.
 */
BE_PolyBivDFT* pvdai_biv_dft_view(const PvdaBackend* module, BE_PolyBivDFT* a, uint64_t offset);

/** @brief Const version of pvdai_biv_dft_view. */
const BE_PolyBivDFT* pvdai_biv_dft_view_const(const PvdaBackend* module, const BE_PolyBivDFT* a, uint64_t offset);

/** @brief res = a + b in the DFT domain. */
int pvdai_biv_dft_add(const PvdaBackend* module, BE_PolyBivDFT* res, uint64_t res_size, const BE_PolyBivDFT* a,
                      uint64_t a_size, const BE_PolyBivDFT* b, uint64_t b_size);

// =============================================
// |                                           |
// |          Scalar-vector products           |
// |                                           |
// =============================================

/** @brief res = DFT(ppol * a), polynomial by polynomial. */
int pvdai_biv_svp(const PvdaBackend* module, BE_PolyBivDFT* res, uint64_t res_size, const BE_PolyUnivSvpPrep* ppol,
                  const PolyBiv* a);

/** @brief res = ppol * a in the DFT domain, polynomial by polynomial. */
int pvdai_biv_dft_svp(const PvdaBackend* module, BE_PolyBivDFT* res, uint64_t res_size, const BE_PolyUnivSvpPrep* ppol,
                      const BE_PolyBivDFT* a, uint64_t a_size);

// =============================================
// |                                           |
// |             BE_PolyBivVmpPrep             |
// |                                           |
// =============================================

/** @brief Allocates a vector of size polynomials prepared for vector-matrix products. @return NULL on failure. */
BE_PolyBivVmpPrep* pvdai_biv_prep_new(const PvdaBackend* module, uint64_t size);

/** @brief Frees a prepared vector. Accepts NULL. */
void pvdai_biv_prep_free(const PvdaBackend* module, BE_PolyBivVmpPrep* a);

size_t pvdai_biv_coef_to_prep_scratch_bytes(const PvdaBackend* module, uint64_t res_size, uint64_t a_size);

/** @brief Prepares the polynomials of a as a vector of res_size rows for vector-matrix products. */
int pvdai_biv_coef_to_prep(const PvdaBackend* module, BE_PolyBivVmpPrep* res, uint64_t res_size, const PolyBiv* a,
                           PvdaScratch* scratch);

// =============================================
// |                                           |
// |              BE_PolyMatVmpPrep            |
// |                                           |
// =============================================

/** @brief Allocates a matrix of nrows * ncols prepared polynomials. @return NULL on failure. */
BE_PolyMatVmpPrep* pvdai_mat_prep_new(const PvdaBackend* module, uint64_t nrows, uint64_t ncols);

/** @brief Frees a prepared matrix. Accepts NULL. */
void pvdai_mat_prep_free(const PvdaBackend* module, BE_PolyMatVmpPrep* a);

size_t pvdai_mat_coef_to_prep_scratch_bytes(const PvdaBackend* module, uint64_t nrows, uint64_t ncols);

/**
 * @brief Prepares a matrix of nrows * ncols polynomials for vector-matrix products.
 *
 * The matrix is given row-major as the polynomials of a: polynomial (i, j) is limb i * ncols + j of a.
 *
 * @pre a->nb_limbs == nrows * ncols and a->stride == a->nn (returns -1 otherwise)
 */
int pvdai_mat_coef_to_prep(const PvdaBackend* module, BE_PolyMatVmpPrep* res, const PolyBiv* a, uint64_t nrows,
                           uint64_t ncols, PvdaScratch* scratch);

// =============================================
// |                                           |
// |          Vector-matrix products           |
// |                                           |
// =============================================

size_t pvdai_biv_vmp_scratch_bytes(const PvdaBackend* module, uint64_t res_size, uint64_t a_size, uint64_t nrows,
                                   uint64_t ncols);

/** @brief res = DFT(a) * pmat, a being a vector of polynomials in the coefficient domain. */
int pvdai_biv_vmp(const PvdaBackend* module, BE_PolyBivDFT* res, uint64_t res_size, const PolyBiv* a,
                  const BE_PolyMatVmpPrep* pmat, uint64_t nrows, uint64_t ncols, PvdaScratch* scratch);

size_t pvdai_biv_dft_vmp_scratch_bytes(const PvdaBackend* module, uint64_t res_size, uint64_t a_size, uint64_t nrows,
                                       uint64_t ncols);

/** @brief res = a * pmat, a being a vector of a_size DFT polynomials. */
int pvdai_biv_dft_vmp(const PvdaBackend* module, BE_PolyBivDFT* res, uint64_t res_size, const BE_PolyBivDFT* a,
                      uint64_t a_size, const BE_PolyMatVmpPrep* pmat, uint64_t nrows, uint64_t ncols,
                      PvdaScratch* scratch);

size_t pvdai_biv_prep_vmp_scratch_bytes(const PvdaBackend* module, uint64_t res_size, uint64_t a_size, uint64_t nrows,
                                        uint64_t ncols);

/** @brief res = a * pmat, a being a prepared vector of a_size polynomials. */
int pvdai_biv_prep_vmp(const PvdaBackend* module, BE_PolyBivDFT* res, uint64_t res_size, const BE_PolyBivVmpPrep* a,
                       uint64_t a_size, const BE_PolyMatVmpPrep* pmat, uint64_t nrows, uint64_t ncols,
                       PvdaScratch* scratch);

// =============================================
// |                                           |
// |          Coefficient arithmetic           |
// |                                           |
// =============================================

size_t pvdai_biv_normalize_scratch_bytes(const PvdaBackend* module);

/** @brief res = a with carries propagated across limbs in base 2^log2_base. */
int pvdai_biv_normalize(const PvdaBackend* module, uint64_t log2_base, PolyBiv* res, const PolyBiv* a,
                        PvdaScratch* scratch);

size_t pvdai_univ_mul_scratch_bytes(const PvdaBackend* module);

/** @brief res = a * b in \ZnX, exact for small coefficients. */
int pvdai_univ_mul(const PvdaBackend* module, PolyUnivZnx* res, const PolyUnivZnx* a, const PolyUnivZnx* b,
                   PvdaScratch* scratch);

/** @brief res = -a, limb by limb. */
int pvdai_biv_neg(const PvdaBackend* module, PolyBiv* res, const PolyBiv* a);

/** @brief res = a + b, limb by limb. */
int pvdai_biv_add(const PvdaBackend* module, PolyBiv* res, const PolyBiv* a, const PolyBiv* b);

/** @brief res = a - b, limb by limb. */
int pvdai_biv_sub(const PvdaBackend* module, PolyBiv* res, const PolyBiv* a, const PolyBiv* b);

/** @brief res = a(X^p). */
int pvdai_univ_automorphism(const PvdaBackend* module, int64_t p, PolyUnivZnx* res, const PolyUnivZnx* a);

/** @brief res = a(X^p), limb by limb. */
int pvdai_biv_automorphism(const PvdaBackend* module, int64_t p, PolyBiv* res, const PolyBiv* a);

/** @brief res = X^p * a, limb by limb. */
int pvdai_biv_rotate(const PvdaBackend* module, int64_t p, PolyBiv* res, const PolyBiv* a);

#ifdef __cplusplus
}
#endif

#endif
