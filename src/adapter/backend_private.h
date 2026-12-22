#ifndef PVDA_ADAPTER_BACKEND_PRIVATE_H
#define PVDA_ADAPTER_BACKEND_PRIVATE_H

#include <stddef.h>
#include <stdint.h>

#include "adapter/backend_internal.h"
#include "common/scratch_internal.h"
#include "pvda/adapter/backend.h"
#include "pvda/types/poly.h"

/**
 * @file backend_private.h
 *
 * @brief Internals of the adapter: the backend object and the virtual table that dispatches each function of
 * backend_internal.h to the implementation of the backend.
 *
 * An implementation provides a constructor that calls pvdai_backend_new, sets impl and fills every entry of vt.
 * The entries follow the contract of backend_internal.h. The dispatch functions check the ring dimension and the
 * backend of the arguments before calling them. The `_zero_secure` entries overwrite memory with zeros before it is
 * freed, in a way that is not optimized away.
 */

typedef struct pvda_virtual_table
{
	/** @brief Frees the implementation state. */
	void (*impl_free)(void* impl);

	int64_t* (*biv_mem_new)(const PvdaBackend* module, uint64_t nb_limbs);
	void (*biv_mem_free)(const PvdaBackend* module, int64_t* ptr);
	void (*biv_mem_zero_secure)(const PvdaBackend* module, int64_t* ptr, uint64_t nb_limbs);
	int (*biv_copy)(const PvdaBackend* module, const PvdaBivView* res, const PvdaBivView* a);
	int (*biv_zero)(const PvdaBackend* module, const PvdaBivView* res);
	int (*biv_load)(const PvdaBackend* module, const PvdaBivView* res, const int64_t* src);
	int (*biv_store)(const PvdaBackend* module, int64_t* dst, const PvdaBivView* a);

	PvdaZnxDft* (*znx_dft_new)(const PvdaBackend* module);
	void (*znx_dft_free)(const PvdaBackend* module, PvdaZnxDft* a);
	int (*znx_coef_to_dft)(const PvdaBackend* module, PvdaZnxDft* res, const PvdaZnx* a);
	size_t (*znx_dft_to_coef_scratch_bytes)(const PvdaBackend* module);
	int (*znx_dft_to_coef)(const PvdaBackend* module, PvdaZnx* res, const PvdaZnxDft* a, PvdaScratch* scratch);
	PvdaBivDft* (*znx_dft_view)(const PvdaBackend* module, PvdaZnxDft* a);
	const PvdaBivDft* (*znx_dft_view_const)(const PvdaBackend* module, const PvdaZnxDft* a);

	PvdaZnxPrep* (*znx_prep_new)(const PvdaBackend* module);
	void (*znx_prep_free)(const PvdaBackend* module, PvdaZnxPrep* a);
	void (*znx_prep_zero_secure)(const PvdaBackend* module, PvdaZnxPrep* a);
	int (*znx_coef_to_prep)(const PvdaBackend* module, PvdaZnxPrep* res, const PvdaZnx* a);

	PvdaBivDft* (*biv_dft_new)(const PvdaBackend* module, uint64_t size);
	void (*biv_dft_free)(const PvdaBackend* module, PvdaBivDft* a);
	void (*biv_dft_zero_secure)(const PvdaBackend* module, PvdaBivDft* a, uint64_t size);
	int (*biv_coef_to_dft)(const PvdaBackend* module, PvdaBivDft* res, uint64_t res_size, const PvdaBivView* a);
	size_t (*biv_dft_to_coef_scratch_bytes)(const PvdaBackend* module);
	int (*biv_dft_to_coef)(const PvdaBackend* module, const PvdaBivView* res, const PvdaBivDft* a, uint64_t a_size,
	                       PvdaScratch* scratch);
	PvdaBivDft* (*biv_dft_view)(const PvdaBackend* module, PvdaBivDft* a, uint64_t offset);
	const PvdaBivDft* (*biv_dft_view_const)(const PvdaBackend* module, const PvdaBivDft* a, uint64_t offset);
	int (*biv_dft_add)(const PvdaBackend* module, PvdaBivDft* res, uint64_t res_size, const PvdaBivDft* a,
	                   uint64_t a_size, const PvdaBivDft* b, uint64_t b_size);

	int (*biv_svp)(const PvdaBackend* module, PvdaBivDft* res, uint64_t res_size, const PvdaZnxPrep* ppol,
	               const PvdaBivView* a);
	int (*biv_dft_svp)(const PvdaBackend* module, PvdaBivDft* res, uint64_t res_size, const PvdaZnxPrep* ppol,
	                   const PvdaBivDft* a, uint64_t a_size);

	PvdaBivPrep* (*biv_prep_new)(const PvdaBackend* module, uint64_t size);
	void (*biv_prep_free)(const PvdaBackend* module, PvdaBivPrep* a);
	size_t (*biv_coef_to_prep_scratch_bytes)(const PvdaBackend* module, uint64_t res_size, uint64_t a_size);
	int (*biv_coef_to_prep)(const PvdaBackend* module, PvdaBivPrep* res, uint64_t res_size, const PvdaBivView* a,
	                        PvdaScratch* scratch);

	PvdaMatPrep* (*mat_prep_new)(const PvdaBackend* module, uint64_t nrows, uint64_t ncols);
	void (*mat_prep_free)(const PvdaBackend* module, PvdaMatPrep* a);
	size_t (*mat_coef_to_prep_scratch_bytes)(const PvdaBackend* module, uint64_t nrows, uint64_t ncols);
	int (*mat_coef_to_prep)(const PvdaBackend* module, PvdaMatPrep* res, const PvdaBivView* a, uint64_t nrows,
	                        uint64_t ncols, PvdaScratch* scratch);

	size_t (*biv_vmp_scratch_bytes)(const PvdaBackend* module, uint64_t res_size, uint64_t a_size, uint64_t nrows,
	                                uint64_t ncols);
	int (*biv_vmp)(const PvdaBackend* module, PvdaBivDft* res, uint64_t res_size, const PvdaBivView* a,
	               const PvdaMatPrep* pmat, uint64_t nrows, uint64_t ncols, PvdaScratch* scratch);
	size_t (*biv_dft_vmp_scratch_bytes)(const PvdaBackend* module, uint64_t res_size, uint64_t a_size, uint64_t nrows,
	                                    uint64_t ncols);
	int (*biv_dft_vmp)(const PvdaBackend* module, PvdaBivDft* res, uint64_t res_size, const PvdaBivDft* a,
	                   uint64_t a_size, const PvdaMatPrep* pmat, uint64_t nrows, uint64_t ncols, PvdaScratch* scratch);
	size_t (*biv_prep_vmp_scratch_bytes)(const PvdaBackend* module, uint64_t res_size, uint64_t a_size, uint64_t nrows,
	                                     uint64_t ncols);
	int (*biv_prep_vmp)(const PvdaBackend* module, PvdaBivDft* res, uint64_t res_size, const PvdaBivPrep* a,
	                    uint64_t a_size, const PvdaMatPrep* pmat, uint64_t nrows, uint64_t ncols, PvdaScratch* scratch);

	size_t (*biv_normalize_scratch_bytes)(const PvdaBackend* module);
	int (*biv_normalize)(const PvdaBackend* module, uint64_t log2_base, const PvdaBivView* res, const PvdaBivView* a,
	                     PvdaScratch* scratch);
	size_t (*znx_mul_scratch_bytes)(const PvdaBackend* module);
	int (*znx_mul)(const PvdaBackend* module, PvdaZnx* res, const PvdaZnx* a, const PvdaZnx* b, PvdaScratch* scratch);
	int (*biv_neg)(const PvdaBackend* module, const PvdaBivView* res, const PvdaBivView* a);
	int (*biv_add)(const PvdaBackend* module, const PvdaBivView* res, const PvdaBivView* a, const PvdaBivView* b);
	int (*biv_sub)(const PvdaBackend* module, const PvdaBivView* res, const PvdaBivView* a, const PvdaBivView* b);
	int (*znx_automorphism)(const PvdaBackend* module, int64_t p, PvdaZnx* res, const PvdaZnx* a);
	int (*biv_automorphism)(const PvdaBackend* module, int64_t p, const PvdaBivView* res, const PvdaBivView* a);
	int (*biv_rotate)(const PvdaBackend* module, int64_t p, const PvdaBivView* res, const PvdaBivView* a);
} PvdaVirtualTable;

struct pvda_backend
{
	uint64_t nn;          ///< Ring dimension
	void* impl;           ///< Implementation state, owned, freed with vt.impl_free
	PvdaVirtualTable vt;  ///< Arithmetic of the implementation
};

/**
 * @brief Allocates a backend for ring dimension nn, with an empty virtual table.
 *
 * @return The backend, or NULL on failure.
 */
PvdaBackend* pvdai_backend_new(uint64_t nn);

/**
 * @name Coefficient memory in host memory
 *
 * Implementations of the memory entries of the virtual table for a backend whose coefficient memory is host memory.
 * @{
 */
int64_t* pvdai_host_biv_mem_new(const PvdaBackend* module, uint64_t nb_limbs);
void pvdai_host_biv_mem_free(const PvdaBackend* module, int64_t* ptr);
void pvdai_host_biv_mem_zero_secure(const PvdaBackend* module, int64_t* ptr, uint64_t nb_limbs);
int pvdai_host_biv_copy(const PvdaBackend* module, const PvdaBivView* res, const PvdaBivView* a);
int pvdai_host_biv_zero(const PvdaBackend* module, const PvdaBivView* res);
int pvdai_host_biv_load(const PvdaBackend* module, const PvdaBivView* res, const int64_t* src);
int pvdai_host_biv_store(const PvdaBackend* module, int64_t* dst, const PvdaBivView* a);
/** @} */

#endif
