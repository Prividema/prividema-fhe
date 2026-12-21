#ifndef PARTIALGGSW_CIPHERTEXT_H
#define PARTIALGGSW_CIPHERTEXT_H

#include <stdint.h>

#include "ggsw_params.h"
#include "glwe_ciphertext.h"
#include "glwe_key.h"

/**
 * @file glwegadget_ciphertext.h
 *
 * @brief Definition of a GLWEGadget ciphertext, creation, destruction, encryption and transformations thereof
 *
 * Decryption is not implemented nor is it planned:
 * GLWEGadgets are used as an input format for half-external products, not as the main format for encrypted data.
 * They contain multiple encryptions of the same message multiplied by different constants.
 * Thus, decrypting them does not seem to be a useful operation, nor a clearly-defined one:
 * should we output all the products of the message by powers of \f$ 2^{\tilde{K}} \f$ ?
 * Should we check that the decryption correctly gives us such a sequence of plaintexts?
 *
 * Given all of that, we decided not to provide a decryption function.
 * If needed (as in the tests, which one can take as an example) the GLWE decryption function(s) can be used
 * together with the glwegadget_glwe_view function, but, again, outside of debugging it is
 * highly unlikely one might need to do that.
 */

// =============================================
// |                                           |
// |          GLWEGadget Ciphertext            |
// |                                           |
// =============================================

/**
 * @brief A GLWEGadget ciphertext
 */
typedef struct glwegadget_ciphertext
{
	const GLWEGadgetParams* params;  ///< Parameters

	/// @brief internal GLWEGadget data
	/// GLWEGadget data stored as a flattened row-major
	/// matrix of size l_tilde * n_limbs, each row the contents of a GLWECiphertext
	///
	/// See \ref glwegadget_encoding "GLWEGadget's memory layout explanation" for more details
	int64_t* mat;
} GLWEGadgetCiphertext;

/**
 * @brief Creates a new GLWEGadgetCiphertext. This function allocates the memory.
 *
 * @param params_glwegadget The parameters.
 */
GLWEGadgetCiphertext* new_glwegadget(const GLWEGadgetParams* params_glwegadget);

/**
 * @brief Deletes a GLWEGadget ciphertext. This function frees the memory.
 *
 * @param glwegadget_ct The ciphertext to delete.
 */
void delete_glwegadget(GLWEGadgetCiphertext* glwegadget_ct);

/**
 * @brief Encrypts a univariate integer polynomial into a GLWEGadget
 * (also known as halfGGSW in the k=1 case)
 *
 * @param module The underlying compute module
 * @param res The resulting GLWEGadget ciphertext
 * @param sk_prep A prepared secret key
 * @param m_univ The univariate plaintext
 *
 * @retval -1 if an error occurs
 * @retval 0 otherwise
 */
int glwegadget_secret_encrypt(const PvdaBackend* module, GLWEGadgetCiphertext* res,
                              const GLWESecretKeyPrepared* sk_prep, const PolyUnivZnx* m_univ);

/**
 * @brief Encrypts a univariate integer polynomial into a GLWEGadget
 * (also known as halfGGSW in the k=1 case)
 *
 *  TODO: not yet implemented
 *
 * @param module The underlying compute module
 * @param res    The resulting GLWEGadget ciphertext
 * @param pk     A public key
 * @param m_univ The univariate plaintext
 *
 */
void glwegadget_public_encrypt(const PvdaBackend* module, GLWEGadgetCiphertext* res, const GLWEPublicKey* pk,
                               const PolyUnivZnx* m_univ);
/**
 *
 * Encrypts a univariate polynomial with at most d non-zero coefficients
 * into a "packed GLWEGadget" GLWE ciphertext.
 *
 * See https://github.com/Prividema/prividema-fhe/pull/64 for an explanation on "packed" GLWEGadgets
 *
 * TODO: move documentation to the docs folder instead of the PR
 *
 * @retval -1 if an error occurs
 * @retval 0 otherwise
 */
int glwegadget_packed_secret_encrypt(const PvdaBackend* module, GLWECiphertext* res,
                                     const GLWEGadgetParams* params_glwegadget, const GLWESecretKeyPrepared* sk_prep,
                                     const PolyUnivZnx* m_univ, uint64_t d);

/**
 * @brief Retrieve a GLWE from a GLWEGadget (halfGGSW for k = 1).
 *
 * @param glwegadget_ct     The GLWEGadget ciphertext.
 * @param i                 The index of the GLWE to retrieve, from 1 to l_tilde included.
 *
 * @return a GLWECiphertext view (does NOT own memory) of the i-th GLWE.
 */
GLWECiphertext glwegadget_glwe_view(const GLWEGadgetCiphertext* glwegadget_ct, uint64_t i);

// =============================================
// |                                           |
// |      Prepared GLWEGadget Ciphertext	   |
// |                                           |
// =============================================

/**
 * @brief A GLWEGadget ciphertext that has been preprocessed for use in a half-external product
 */
typedef struct glwegadget_ciphertext_prepared
{
	const PvdaBackend* module;       ///< Backend instance
	const GLWEGadgetParams* params;  ///< Parameters
	BE_PolyMatVmpPrep* mat;          ///< Prepared GLWEGadgetCiphertext matrix.
} GLWEGadgetCiphertextPrep;

/**
 * @brief Creates a new prepared GLWEGadget. This function allocates the memory.
 *
 * @param params_glwegadget The parameters.
 *
 */
GLWEGadgetCiphertextPrep* new_glwegadget_prep(const PvdaBackend* module, const GLWEGadgetParams* params_glwegadget);

/**
 * @brief Deletes a prepared GLWEGadget. This function frees the memory.
 *
 * @param glwegadget_prep_ct The ciphertext to delete.
 */
void delete_glwegadget_prep(GLWEGadgetCiphertextPrep* glwegadget_prep_ct);

// =============================================
// |                                           |
// |     GLWEGadget Ciphertext Transforms      |
// |                                           |
// =============================================

/**
 * @brief Prepares a GLWEGadget for use in a half-external product.
 *
 * @param module The underlying backend module
 * @param glwegadget_prep_ct The resulting prepared GLWEGadget
 * @param glwegadget_ct The input GLWEGadget
 *
 * @retval -1 if an error occurs.
 * @retval 0 otherwise.
 */
int glwegadget_prepare(const PvdaBackend* module, GLWEGadgetCiphertextPrep* glwegadget_prep_ct,
                       const GLWEGadgetCiphertext* glwegadget_ct);

// =============================================
// |                                           |
// |        	  Debug Functions              |
// |                                           |
// =============================================

/**
 * @brief Debugging function to inspect GLWEGadgets
 *
 * Intended to inspect GLWEGadget contents for debugging.
 * It takes as input a secret key to decrypt. For debugging, a global variable could
 * be used to store the reference.
 *
 * Prints the n first (lowest degree) coefficients of the decryption.
 * Only able to output the 64 MSBs of the encrypted message/phase
 *
 * @param module The backend module
 * @param glwegadget_ct The GLWEGadget to print
 * @param sk_prep The prepared secret key for the GLWEGadget
 * @param n How many coefficients to print
 */
int print_coefs_gad(const PvdaBackend* module, const GLWEGadgetCiphertext* glwegadget_ct,
                    const GLWESecretKeyPrepared* sk_prep, int n);

#endif  // PARTIALGGSW_CIPHERTEXT_H
