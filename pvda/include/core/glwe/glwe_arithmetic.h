#ifndef GLWE_ARITHMETIC_H
#define GLWE_ARITHMETIC_H

#include "glwe_ciphertext.h"
#include "glwe_key.h"

/**
 * @file glwe_arithmetic.h
 *
 * @brief This file contains arithmetic operations on bivariate GLWE ciphertexts.
 */

// =============================================
// |                                           |
// |             GLWE Ciphertext               |
// |                                           |
// =============================================

/**
 * @brief Normalizes a bivariate GLWE ciphertext.
 *
 * @param module The backend instance.
 * @param res    The result normalized bivariate GLWE ciphertext.
 * @param glwe   The input bivariate GLWE ciphertext.
 *
 * @retval -1 if an error occurs.
 * @retval 0 otherwise.
 */
int glwe_normalize(const PvdaBackend* module, GLWECiphertext* res, const GLWECiphertext* glwe);

/**
 * @brief Adds two bivariate GLWE ciphertexts.
 *
 * @param module   The backend instance.
 * @param res      The result GLWE ciphertext.
 * @param glwe_lhs The left-hand side GLWE ciphertext.
 * @param glwe_rhs The right-hand side GLWE ciphertext.
 *
 * @retval -1 if an error occurs.
 * @retval 0 otherwise.
 */
int glwe_add(const PvdaBackend* module, GLWECiphertext* res, const GLWECiphertext* glwe_lhs,
             const GLWECiphertext* glwe_rhs);

/**
 * @brief Subtracts two bivariate GLWE ciphertexts.
 *
 * @param module Additional information for backend.
 * @param res The result GLWE ciphertext.
 * @param glwe_lhs The left-hand side GLWE ciphertext.
 * @param glwe_rhs The right-hand side GLWE ciphertext.
 *
 * @retval -1 if an error occurs.
 * @retval 0 otherwise.
 */
int glwe_sub(const PvdaBackend* module, GLWECiphertext* res, const GLWECiphertext* glwe_lhs,
             const GLWECiphertext* glwe_rhs);

/**
 * @brief Negates (inverts the sign of) a GLWE
 *
 * @param module Additional information for backend.
 * @param res The result GLWE ciphertext (can be the same as the input for in-place negation).
 * @param glwe The GLWE ciphertext to invert.
 *
 * @retval -1 if an error occurs.
 * @retval 0 otherwise.
 */
int glwe_negate(const PvdaBackend* module, GLWECiphertext* res, const GLWECiphertext* glwe);

/**
 * @brief Multiply a bivGLWE ciphertext by a \ZnX polynomial.
 *
 * @param module Additional information for backend.
 * @param res The result GLWE ciphertext.
 * @param u The \ZnX polynomial, in SVP-prepared form (see univ_znx_to_svp_prep).
 * @param glwe The GLWE ciphertext.
 *
 * @retval -1 if an error occurs
 * @retval 0 otherwise.
 */
int glwe_mult_const(const PvdaBackend* module, GLWECiphertext* res, const BE_PolyUnivSvpPrep* u,
                    const GLWECiphertext* glwe);

// =============================================
// |                                           |
// |           GLWE Ciphertext DFT             |
// |                                           |
// =============================================

/**
 * @brief Adds two bivGLWE ciphertexts.
 *
 * @param res_dft The result bivGLWE ciphertext in the DFT domain.
 * @param glwe_lhs_dft The left-hand side bivGLWE ciphertext in the DFT domain.
 * @param glwe_rhs_dft The right-hand side bivGLWE ciphertext in the DFT domain.
 */
int glwe_dft_add(const PvdaBackend* module, GLWECiphertextDFT* res_dft, const GLWECiphertextDFT* glwe_lhs_dft,
                 const GLWECiphertextDFT* glwe_rhs_dft);

/**
 * @brief Multiply a bivGLWE ciphertext by a \ZnX polynomial in the DFT domain.
 *
 * @param module Additional information for backend.
 * @param res_dft The result bivGLWE ciphertext in the DFT domain.
 * @param u The \ZnX polynomial, in SVP-prepared form (see univ_znx_to_svp_prep).
 * @param glwe_dft The bivGLWE ciphertext in the DFT domain.
 *
 * @retval -1 if an error occurs.
 * @retval 0 otherwise.
 */
int glwe_dft_mult_const(const PvdaBackend* module, GLWECiphertextDFT* res_dft, const BE_PolyUnivSvpPrep* u,
                        const GLWECiphertextDFT* glwe_dft);

#endif  // GLWE_ARITHMETIC_H
