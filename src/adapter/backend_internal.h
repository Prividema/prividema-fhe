#ifndef PVDA_ADAPTER_BACKEND_INTERNAL_H
#define PVDA_ADAPTER_BACKEND_INTERNAL_H

#include <stddef.h>
#include <stdint.h>

#include "common/scratch_internal.h"
#include "pvda/adapter/backend.h"
#include "pvda/adapter/rng.h"
#include "pvda/types/poly.h"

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
 * - Memory: univariate polynomials (PvdaZnx) are host memory of N coefficients, N being the ring dimension of the
 *   backend. Bivariate coefficient memory belongs to the backend: it is allocated by pvdai_biv_mem_new, and the host
 *   reads or writes it only through pvdai_biv_load and pvdai_biv_store. A PvdaBivView describes nb_limbs limbs of N
 *   coefficients, limb i starting at ptr + i * stride. A view whose nn is not N is rejected
 *   (PVDA_STATUS_SIZE_MISMATCH), and so is a view whose backend is not this one (PVDA_STATUS_INVALID_ARGUMENT),
 *   except the input of pvdai_biv_copy.
 * - Transform domains: PvdaZnxDft and PvdaBivDft (DFT), PvdaZnxPrep, PvdaBivPrep and PvdaMatPrep (prepared
 *   operands) are opaque. Only the backend reads or writes them, in its own layout. Their number of polynomials is
 *   passed next to them.
 * - Normalization: only pvdai_biv_normalize propagates carries. The other functions work limb by limb, without carry
 *   propagation. Conversions out of a transform domain round to the nearest int64_t.
 * - Ring dimension: a backend may not support every operation for every ring dimension. An unsupported one returns
 *   PVDA_STATUS_BACKEND.
 * - Sizes: in the limb-wise operations (copy, add, sub, neg, rotate, automorphism, DFT conversions and products), the
 *   missing limbs of an input are read as zero, output limbs beyond the result are set to zero, and input limbs
 *   beyond the output are ignored.
 * - Aliasing: the output may be the same object as an input (same pointer, size and stride), except in the
 *   vector-matrix products (`_vmp`). Partial overlap is undefined.
 * - Scratch: a function with a PvdaScratch* argument takes its temporary memory from it, or allocates it when the
 *   argument is NULL. Its `_scratch_bytes` query returns the size it takes.
 * - Secrets: the `_free_secure` functions wipe the memory before freeing it. The functions applied to data derived
 *   from a secret key (scalar-vector products, inverse DFT, normalization) wipe the temporary memory they use.
 * - Errors: the functions returning an int return 0 on success and a negative PvdaStatus on failure.
 */

// =============================================
// |                                           |
// |           Coefficient memory              |
// |                                           |
// =============================================

/** @brief Allocates nb_limbs limbs of N zero coefficients, with stride N. @return NULL on failure. */
int64_t* pvdai_biv_mem_new(const PvdaBackend* module, uint64_t nb_limbs);

/** @brief Frees memory from pvdai_biv_mem_new. Accepts NULL. */
void pvdai_biv_mem_free(const PvdaBackend* module, int64_t* ptr);

/** @brief Wipes and frees memory of nb_limbs limbs from pvdai_biv_mem_new. Accepts NULL. */
void pvdai_biv_mem_free_secure(const PvdaBackend* module, int64_t* ptr, uint64_t nb_limbs);

/** @brief res = a, limb by limb. a can belong to another backend of the same ring dimension. */
int pvdai_biv_copy(const PvdaBackend* module, const PvdaBivView* res, const PvdaBivView* a);

/** @brief Sets every limb of res to 0. */
int pvdai_biv_zero(const PvdaBackend* module, const PvdaBivView* res);

/** @brief Writes res from the host buffer src of res->nb_limbs limbs of N coefficients, with stride N. */
int pvdai_biv_load(const PvdaBackend* module, const PvdaBivView* res, const int64_t* src);

/** @brief Reads a into the host buffer dst of a->nb_limbs limbs of N coefficients, with stride N. */
int pvdai_biv_store(const PvdaBackend* module, int64_t* dst, const PvdaBivView* a);

// =============================================
// |                                           |
// |              PvdaZnxDft            |
// |                                           |
// =============================================

/** @brief Allocates a univariate DFT polynomial. @return NULL on failure. */
PvdaZnxDft* pvdai_znx_dft_new(const PvdaBackend* module);

/** @brief Frees a univariate DFT polynomial. Accepts NULL. */
void pvdai_znx_dft_free(const PvdaBackend* module, PvdaZnxDft* a);

/** @brief Wipes and frees a univariate DFT polynomial. Accepts NULL. */
void pvdai_znx_dft_free_secure(const PvdaBackend* module, PvdaZnxDft* a);

/** @brief res = DFT(a). */
int pvdai_znx_coef_to_dft(const PvdaBackend* module, PvdaZnxDft* res, const PvdaZnx* a);

size_t pvdai_znx_dft_to_coef_scratch_bytes(const PvdaBackend* module);

/** @brief res = DFT^-1(a), not normalized. */
int pvdai_znx_dft_to_coef(const PvdaBackend* module, PvdaZnx* res, const PvdaZnxDft* a, PvdaScratch* scratch);

/**
 * @brief View of a univariate DFT polynomial as a one-polynomial bivariate DFT. Does not allocate or copy.
 *
 * The view is valid as long as a is, and must not be freed.
 */
PvdaBivDft* pvdai_znx_dft_view(const PvdaBackend* module, PvdaZnxDft* a);

/** @brief Const version of pvdai_znx_dft_view. */
const PvdaBivDft* pvdai_znx_dft_view_const(const PvdaBackend* module, const PvdaZnxDft* a);

// =============================================
// |                                           |
// |             PvdaZnxPrep            |
// |                                           |
// =============================================

/** @brief Allocates a univariate polynomial prepared for scalar-vector products. @return NULL on failure. */
PvdaZnxPrep* pvdai_znx_prep_new(const PvdaBackend* module);

/** @brief Frees a prepared univariate polynomial. Accepts NULL. */
void pvdai_znx_prep_free(const PvdaBackend* module, PvdaZnxPrep* a);

/** @brief Wipes and frees a prepared univariate polynomial. Accepts NULL. */
void pvdai_znx_prep_free_secure(const PvdaBackend* module, PvdaZnxPrep* a);

/** @brief Prepares a for scalar-vector products. */
int pvdai_znx_coef_to_prep(const PvdaBackend* module, PvdaZnxPrep* res, const PvdaZnx* a);

// =============================================
// |                                           |
// |                PvdaBivDft              |
// |                                           |
// =============================================

/** @brief Allocates a vector of size DFT polynomials. @return NULL on failure. */
PvdaBivDft* pvdai_biv_dft_new(const PvdaBackend* module, uint64_t size);

/** @brief Frees a vector of DFT polynomials. Accepts NULL. */
void pvdai_biv_dft_free(const PvdaBackend* module, PvdaBivDft* a);

/** @brief Wipes and frees a vector of size DFT polynomials. Accepts NULL. */
void pvdai_biv_dft_free_secure(const PvdaBackend* module, PvdaBivDft* a, uint64_t size);

/** @brief DFT of the a->nb_limbs polynomials of a into the res_size DFT polynomials of res. */
int pvdai_biv_coef_to_dft(const PvdaBackend* module, PvdaBivDft* res, const PvdaBivView* a, uint64_t res_size);

size_t pvdai_biv_dft_to_coef_scratch_bytes(const PvdaBackend* module);

/**
 * @brief Inverse DFT of the a_size DFT polynomials of a into the res->nb_limbs limbs of res, not normalized.
 *
 * @pre res->stride == res->nn (PVDA_STATUS_INVALID_ARGUMENT otherwise)
 */
int pvdai_biv_dft_to_coef(const PvdaBackend* module, const PvdaBivView* res, const PvdaBivDft* a, uint64_t a_size,
                          PvdaScratch* scratch);

/**
 * @brief View of a DFT vector starting at its offset'th DFT polynomial. Does not allocate or copy.
 *
 * The view is valid as long as a is, must not be freed, and holds the DFT polynomials offset, offset + 1, ... of a.
 * DFT vectors have no stride. In a GLWE DFT, limb i of element j is at index i * (k + 1) + j, as in the coefficient
 * domain, so a view at offset i * (k + 1) gives limb i of all k + 1 elements. All the limbs of one element are
 * strided and cannot be viewed this way.
 */
PvdaBivDft* pvdai_biv_dft_view(const PvdaBackend* module, PvdaBivDft* a, uint64_t offset);

/** @brief Const version of pvdai_biv_dft_view. */
const PvdaBivDft* pvdai_biv_dft_view_const(const PvdaBackend* module, const PvdaBivDft* a, uint64_t offset);

/** @brief res = a + b in the DFT domain. */
int pvdai_biv_dft_add(const PvdaBackend* module, PvdaBivDft* res, uint64_t res_size, const PvdaBivDft* a,
                      uint64_t a_size, const PvdaBivDft* b, uint64_t b_size);

// =============================================
// |                                           |
// |          Scalar-vector products           |
// |                                           |
// =============================================

/** @brief res = DFT(ppol * a), polynomial by polynomial. */
int pvdai_biv_svp(const PvdaBackend* module, PvdaBivDft* res, uint64_t res_size, const PvdaZnxPrep* ppol,
                  const PvdaBivView* a);

/** @brief res = ppol * a in the DFT domain, polynomial by polynomial. */
int pvdai_biv_dft_svp(const PvdaBackend* module, PvdaBivDft* res, uint64_t res_size, const PvdaZnxPrep* ppol,
                      const PvdaBivDft* a, uint64_t a_size);

// =============================================
// |                                           |
// |             PvdaBivPrep             |
// |                                           |
// =============================================

/** @brief Allocates a vector of size polynomials prepared for vector-matrix products. @return NULL on failure. */
PvdaBivPrep* pvdai_biv_prep_new(const PvdaBackend* module, uint64_t size);

/** @brief Frees a prepared vector. Accepts NULL. */
void pvdai_biv_prep_free(const PvdaBackend* module, PvdaBivPrep* a);

size_t pvdai_biv_coef_to_prep_scratch_bytes(const PvdaBackend* module, uint64_t res_size, uint64_t a_size);

/** @brief Prepares the polynomials of a as a vector of res_size rows for vector-matrix products. */
int pvdai_biv_coef_to_prep(const PvdaBackend* module, PvdaBivPrep* res, const PvdaBivView* a, uint64_t res_size,
                           PvdaScratch* scratch);

// =============================================
// |                                           |
// |              PvdaMatPrep            |
// |                                           |
// =============================================

/** @brief Allocates a matrix of nrows * ncols prepared polynomials. @return NULL on failure. */
PvdaMatPrep* pvdai_mat_prep_new(const PvdaBackend* module, uint64_t nrows, uint64_t ncols);

/** @brief Frees a prepared matrix. Accepts NULL. */
void pvdai_mat_prep_free(const PvdaBackend* module, PvdaMatPrep* a);

size_t pvdai_mat_coef_to_prep_scratch_bytes(const PvdaBackend* module, uint64_t nrows, uint64_t ncols);

/**
 * @brief Prepares a matrix of nrows * ncols polynomials for vector-matrix products.
 *
 * The matrix is given row-major as the polynomials of a: polynomial (i, j) is limb i * ncols + j of a.
 *
 * @pre a->nb_limbs == nrows * ncols (PVDA_STATUS_SIZE_MISMATCH otherwise)
 * @pre a->stride == a->nn (PVDA_STATUS_INVALID_ARGUMENT otherwise)
 */
int pvdai_mat_coef_to_prep(const PvdaBackend* module, PvdaMatPrep* res, const PvdaBivView* a, uint64_t nrows,
                           uint64_t ncols, PvdaScratch* scratch);

// =============================================
// |                                           |
// |          Vector-matrix products           |
// |                                           |
// =============================================

size_t pvdai_biv_vmp_scratch_bytes(const PvdaBackend* module, uint64_t res_size, uint64_t a_size, uint64_t nrows,
                                   uint64_t ncols);

/** @brief res = DFT(a) * pmat, a being a vector of polynomials in the coefficient domain. */
int pvdai_biv_vmp(const PvdaBackend* module, PvdaBivDft* res, uint64_t res_size, const PvdaBivView* a,
                  const PvdaMatPrep* pmat, uint64_t nrows, uint64_t ncols, PvdaScratch* scratch);

size_t pvdai_biv_dft_vmp_scratch_bytes(const PvdaBackend* module, uint64_t res_size, uint64_t a_size, uint64_t nrows,
                                       uint64_t ncols);

/** @brief res = a * pmat, a being a vector of a_size DFT polynomials. */
int pvdai_biv_dft_vmp(const PvdaBackend* module, PvdaBivDft* res, uint64_t res_size, const PvdaBivDft* a,
                      uint64_t a_size, const PvdaMatPrep* pmat, uint64_t nrows, uint64_t ncols, PvdaScratch* scratch);

size_t pvdai_biv_prep_vmp_scratch_bytes(const PvdaBackend* module, uint64_t res_size, uint64_t a_size, uint64_t nrows,
                                        uint64_t ncols);

/** @brief res = a * pmat, a being a prepared vector of a_size polynomials. */
int pvdai_biv_prep_vmp(const PvdaBackend* module, PvdaBivDft* res, uint64_t res_size, const PvdaBivPrep* a,
                       uint64_t a_size, const PvdaMatPrep* pmat, uint64_t nrows, uint64_t ncols, PvdaScratch* scratch);

// =============================================
// |                                           |
// |          Coefficient arithmetic           |
// |                                           |
// =============================================

size_t pvdai_biv_normalize_scratch_bytes(const PvdaBackend* module);

/** @brief res = a with carries propagated across limbs in base 2^log2_base. */
int pvdai_biv_normalize(const PvdaBackend* module, uint64_t log2_base, const PvdaBivView* res, const PvdaBivView* a,
                        PvdaScratch* scratch);

size_t pvdai_znx_mul_scratch_bytes(const PvdaBackend* module);

/** @brief res = a * b in \ZnX, exact for small coefficients. */
int pvdai_znx_mul(const PvdaBackend* module, PvdaZnx* res, const PvdaZnx* a, const PvdaZnx* b, PvdaScratch* scratch);

/** @brief res = -a, limb by limb. */
int pvdai_biv_neg(const PvdaBackend* module, const PvdaBivView* res, const PvdaBivView* a);

/** @brief res = a + b, limb by limb. */
int pvdai_biv_add(const PvdaBackend* module, const PvdaBivView* res, const PvdaBivView* a, const PvdaBivView* b);

/** @brief res = a - b, limb by limb. */
int pvdai_biv_sub(const PvdaBackend* module, const PvdaBivView* res, const PvdaBivView* a, const PvdaBivView* b);

/** @brief res = a(X^p). */
int pvdai_znx_automorphism(const PvdaBackend* module, PvdaZnx* res, const PvdaZnx* a, int64_t p);

/** @brief res = a(X^p), limb by limb. */
int pvdai_biv_automorphism(const PvdaBackend* module, const PvdaBivView* res, const PvdaBivView* a, int64_t p);

/** @brief res = X^p * a, limb by limb. */
int pvdai_biv_rotate(const PvdaBackend* module, const PvdaBivView* res, const PvdaBivView* a, int64_t p);

#ifdef __cplusplus
}
#endif

#endif
