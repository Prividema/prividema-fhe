#ifndef PVDA_BACKEND_PRIVATE_H
#define PVDA_BACKEND_PRIVATE_H

#include <stddef.h>
#include <stdint.h>

#include "backend.h"
#include "backend_internal.h"
#include "pvda/common/scratch.h"
#include "pvda_types.h"
#include "rng.h"

/**
 * @file backend_private.h
 *
 * @brief Internals of the adapter: the backend object and the virtual table that dispatches each function of
 * backend_internal.h to the implementation of the backend.
 *
 * An implementation provides a constructor that calls pvdai_backend_new, sets impl and fills every entry of vt.
 * The entries follow the contract of backend_internal.h. The dispatch functions check the ring dimension of the
 * PolyBiv arguments before calling them.
 */

typedef struct pvda_virtual_table
{
	/** @brief Frees the implementation state. */
	void (*impl_free)(void* impl);

	BE_PolyUnivZnxDFT* (*univ_dft_new)(const PvdaBackend* module);
	void (*univ_dft_free)(const PvdaBackend* module, BE_PolyUnivZnxDFT* a);
	int (*univ_coef_to_dft)(const PvdaBackend* module, BE_PolyUnivZnxDFT* res, const PolyUnivZnx* a);
	size_t (*univ_dft_to_coef_scratch_bytes)(const PvdaBackend* module);
	int (*univ_dft_to_coef)(const PvdaBackend* module, PolyUnivZnx* res, const BE_PolyUnivZnxDFT* a,
	                        PvdaScratch* scratch);
	const BE_PolyBivDFT* (*univ_dft_view)(const PvdaBackend* module, const BE_PolyUnivZnxDFT* a);

	BE_PolyUnivSvpPrep* (*univ_prep_new)(const PvdaBackend* module);
	void (*univ_prep_free)(const PvdaBackend* module, BE_PolyUnivSvpPrep* a);
	int (*univ_coef_to_prep)(const PvdaBackend* module, BE_PolyUnivSvpPrep* res, const PolyUnivZnx* a);

	BE_PolyBivDFT* (*biv_dft_new)(const PvdaBackend* module, uint64_t size);
	void (*biv_dft_free)(const PvdaBackend* module, BE_PolyBivDFT* a);
	int (*biv_coef_to_dft)(const PvdaBackend* module, BE_PolyBivDFT* res, uint64_t res_size, const PolyBiv* a);
	size_t (*biv_dft_to_coef_scratch_bytes)(const PvdaBackend* module);
	int (*biv_dft_to_coef)(const PvdaBackend* module, PolyBiv* res, const BE_PolyBivDFT* a, uint64_t a_size,
	                       PvdaScratch* scratch);
	const BE_PolyBivDFT* (*biv_dft_view)(const PvdaBackend* module, const BE_PolyBivDFT* a, uint64_t offset);
	int (*biv_dft_add)(const PvdaBackend* module, BE_PolyBivDFT* res, uint64_t res_size, const BE_PolyBivDFT* a,
	                   uint64_t a_size, const BE_PolyBivDFT* b, uint64_t b_size);

	int (*biv_svp)(const PvdaBackend* module, BE_PolyBivDFT* res, uint64_t res_size, const BE_PolyUnivSvpPrep* ppol,
	               const PolyBiv* a);
	int (*biv_dft_svp)(const PvdaBackend* module, BE_PolyBivDFT* res, uint64_t res_size, const BE_PolyUnivSvpPrep* ppol,
	                   const BE_PolyBivDFT* a, uint64_t a_size);

	BE_PolyBivVmpPrep* (*biv_prep_new)(const PvdaBackend* module, uint64_t size);
	void (*biv_prep_free)(const PvdaBackend* module, BE_PolyBivVmpPrep* a);
	size_t (*biv_coef_to_prep_scratch_bytes)(const PvdaBackend* module, uint64_t res_size, uint64_t a_size);
	int (*biv_coef_to_prep)(const PvdaBackend* module, BE_PolyBivVmpPrep* res, uint64_t res_size, const PolyBiv* a,
	                        PvdaScratch* scratch);

	BE_PolyMatVmpPrep* (*mat_prep_new)(const PvdaBackend* module, uint64_t nrows, uint64_t ncols);
	void (*mat_prep_free)(const PvdaBackend* module, BE_PolyMatVmpPrep* a);
	size_t (*mat_coef_to_prep_scratch_bytes)(const PvdaBackend* module, uint64_t nrows, uint64_t ncols);
	int (*mat_coef_to_prep)(const PvdaBackend* module, BE_PolyMatVmpPrep* res, const PolyBiv* a, uint64_t nrows,
	                        uint64_t ncols, PvdaScratch* scratch);

	size_t (*biv_vmp_scratch_bytes)(const PvdaBackend* module, uint64_t res_size, uint64_t a_size, uint64_t nrows,
	                                uint64_t ncols);
	int (*biv_vmp)(const PvdaBackend* module, BE_PolyBivDFT* res, uint64_t res_size, const PolyBiv* a,
	               const BE_PolyMatVmpPrep* pmat, uint64_t nrows, uint64_t ncols, PvdaScratch* scratch);
	size_t (*biv_dft_vmp_scratch_bytes)(const PvdaBackend* module, uint64_t res_size, uint64_t a_size, uint64_t nrows,
	                                    uint64_t ncols);
	int (*biv_dft_vmp)(const PvdaBackend* module, BE_PolyBivDFT* res, uint64_t res_size, const BE_PolyBivDFT* a,
	                   uint64_t a_size, const BE_PolyMatVmpPrep* pmat, uint64_t nrows, uint64_t ncols,
	                   PvdaScratch* scratch);
	size_t (*biv_prep_vmp_scratch_bytes)(const PvdaBackend* module, uint64_t res_size, uint64_t a_size, uint64_t nrows,
	                                     uint64_t ncols);
	int (*biv_prep_vmp)(const PvdaBackend* module, BE_PolyBivDFT* res, uint64_t res_size, const BE_PolyBivVmpPrep* a,
	                    uint64_t a_size, const BE_PolyMatVmpPrep* pmat, uint64_t nrows, uint64_t ncols,
	                    PvdaScratch* scratch);

	size_t (*biv_normalize_scratch_bytes)(const PvdaBackend* module);
	int (*biv_normalize)(const PvdaBackend* module, uint64_t log2_base, PolyBiv* res, const PolyBiv* a,
	                     PvdaScratch* scratch);
	size_t (*univ_mul_scratch_bytes)(const PvdaBackend* module);
	int (*univ_mul)(const PvdaBackend* module, PolyUnivZnx* res, const PolyUnivZnx* a, const PolyUnivZnx* b,
	                PvdaScratch* scratch);
	int (*biv_neg)(const PvdaBackend* module, PolyBiv* res, const PolyBiv* a);
	int (*biv_add)(const PvdaBackend* module, PolyBiv* res, const PolyBiv* a, const PolyBiv* b);
	int (*biv_sub)(const PvdaBackend* module, PolyBiv* res, const PolyBiv* a, const PolyBiv* b);
	int (*univ_automorphism)(const PvdaBackend* module, int64_t p, PolyUnivZnx* res, const PolyUnivZnx* a);
	int (*biv_automorphism)(const PvdaBackend* module, int64_t p, PolyBiv* res, const PolyBiv* a);
	int (*biv_rotate)(const PvdaBackend* module, int64_t p, PolyBiv* res, const PolyBiv* a);
} PvdaVirtualTable;

struct pvda_module_t
{
	uint64_t nn;          ///< Ring dimension
	void* impl;           ///< Implementation state, owned, freed with vt.impl_free
	PvdaVirtualTable vt;  ///< Arithmetic of the implementation
	PvdaRng* rng;         ///< Randomness, owned
};

/**
 * @brief Allocates a backend for ring dimension nn, with an empty virtual table and an RNG of type
 * pvda_rng_get_default_type() in system mode.
 *
 * @return The backend, or NULL on failure.
 */
PvdaBackend* pvdai_backend_new(uint64_t nn);

#endif
