#include "backend.h"

#include <stdlib.h>

#include "backend_internal.h"
#include "backend_private.h"
#include "common/log_internal.h"

// Rejects a PolyBiv whose ring dimension is not the one of the backend.
#define CHECK_RING(module, biv)                                                                              \
	do                                                                                                       \
	{                                                                                                        \
		if ((biv)->nn != (module)->nn)                                                                       \
			return pvdai_log_print_error(PVDA_STATUS_SIZE_MISMATCH,                                          \
			                             "adapter: ring dimension of the input does not match the backend"); \
	} while (0)

// =============================================
// |                                           |
// |              Backend                      |
// |                                           |
// =============================================

PvdaBackend* pvdai_backend_new(uint64_t nn)
{
	PvdaBackend* module = calloc(1, sizeof(PvdaBackend));
	if (!module)
	{
		pvdai_log_print_error(PVDA_STATUS_ALLOC, "%s", "backend allocation failed");
		return NULL;
	}
	module->nn  = nn;
	module->rng = pvda_rng_new(pvda_rng_get_default_type(), NULL);
	if (!module->rng)
	{
		free(module);
		return NULL;
	}
	return module;
}

void pvda_delete_backend(PvdaBackend* module)
{
	if (!module) return;
	if (module->vt.impl_free) module->vt.impl_free(module->impl);
	pvda_rng_free(module->rng);
	free(module);
}

uint64_t pvda_module_extract_nn(const PvdaBackend* module) { return module->nn; }

int pvda_backend_set_rng(PvdaBackend* module, PvdaRngType type, const PvdaSeed* seed)
{
	PvdaRng* rng = pvda_rng_new(type, seed);
	if (!rng) return -1;
	pvda_rng_free(module->rng);
	module->rng = rng;
	return 0;
}

PvdaRng* pvdai_backend_get_rng(const PvdaBackend* module) { return module->rng; }

// =============================================
// |                                           |
// |              BE_PolyUnivZnxDFT            |
// |                                           |
// =============================================

BE_PolyUnivZnxDFT* pvdai_univ_dft_new(const PvdaBackend* module) { return module->vt.univ_dft_new(module); }

void pvdai_univ_dft_free(const PvdaBackend* module, BE_PolyUnivZnxDFT* a)
{
	if (!a) return;
	module->vt.univ_dft_free(module, a);
}

int pvdai_univ_coef_to_dft(const PvdaBackend* module, BE_PolyUnivZnxDFT* res, const PolyUnivZnx* a)
{
	return module->vt.univ_coef_to_dft(module, res, a);
}

size_t pvdai_univ_dft_to_coef_scratch_bytes(const PvdaBackend* module)
{
	return module->vt.univ_dft_to_coef_scratch_bytes(module);
}

int pvdai_univ_dft_to_coef(const PvdaBackend* module, PolyUnivZnx* res, const BE_PolyUnivZnxDFT* a,
                           PvdaScratch* scratch)
{
	return module->vt.univ_dft_to_coef(module, res, a, scratch);
}

BE_PolyBivDFT* pvdai_univ_dft_view(const PvdaBackend* module, BE_PolyUnivZnxDFT* a)
{
	// The view refers to a, which the caller can modify
	return (BE_PolyBivDFT*)module->vt.univ_dft_view(module, a);
}

const BE_PolyBivDFT* pvdai_univ_dft_view_const(const PvdaBackend* module, const BE_PolyUnivZnxDFT* a)
{
	return module->vt.univ_dft_view(module, a);
}

// =============================================
// |                                           |
// |             BE_PolyUnivSvpPrep            |
// |                                           |
// =============================================

BE_PolyUnivSvpPrep* pvdai_univ_prep_new(const PvdaBackend* module) { return module->vt.univ_prep_new(module); }

void pvdai_univ_prep_free(const PvdaBackend* module, BE_PolyUnivSvpPrep* a)
{
	if (!a) return;
	module->vt.univ_prep_free(module, a);
}

int pvdai_univ_coef_to_prep(const PvdaBackend* module, BE_PolyUnivSvpPrep* res, const PolyUnivZnx* a)
{
	return module->vt.univ_coef_to_prep(module, res, a);
}

// =============================================
// |                                           |
// |                BE_PolyBivDFT              |
// |                                           |
// =============================================

BE_PolyBivDFT* pvdai_biv_dft_new(const PvdaBackend* module, uint64_t size)
{
	return module->vt.biv_dft_new(module, size);
}

void pvdai_biv_dft_free(const PvdaBackend* module, BE_PolyBivDFT* a)
{
	if (!a) return;
	module->vt.biv_dft_free(module, a);
}

int pvdai_biv_coef_to_dft(const PvdaBackend* module, BE_PolyBivDFT* res, uint64_t res_size, const PolyBiv* a)
{
	CHECK_RING(module, a);
	return module->vt.biv_coef_to_dft(module, res, res_size, a);
}

size_t pvdai_biv_dft_to_coef_scratch_bytes(const PvdaBackend* module)
{
	return module->vt.biv_dft_to_coef_scratch_bytes(module);
}

int pvdai_biv_dft_to_coef(const PvdaBackend* module, PolyBiv* res, const BE_PolyBivDFT* a, uint64_t a_size,
                          PvdaScratch* scratch)
{
	CHECK_RING(module, res);
	return module->vt.biv_dft_to_coef(module, res, a, a_size, scratch);
}

BE_PolyBivDFT* pvdai_biv_dft_view(const PvdaBackend* module, BE_PolyBivDFT* a, uint64_t offset)
{
	// The view refers to a, which the caller can modify
	return (BE_PolyBivDFT*)module->vt.biv_dft_view(module, a, offset);
}

const BE_PolyBivDFT* pvdai_biv_dft_view_const(const PvdaBackend* module, const BE_PolyBivDFT* a, uint64_t offset)
{
	return module->vt.biv_dft_view(module, a, offset);
}

int pvdai_biv_dft_add(const PvdaBackend* module, BE_PolyBivDFT* res, uint64_t res_size, const BE_PolyBivDFT* a,
                      uint64_t a_size, const BE_PolyBivDFT* b, uint64_t b_size)
{
	return module->vt.biv_dft_add(module, res, res_size, a, a_size, b, b_size);
}

// =============================================
// |                                           |
// |          Scalar-vector products           |
// |                                           |
// =============================================

int pvdai_biv_svp(const PvdaBackend* module, BE_PolyBivDFT* res, uint64_t res_size, const BE_PolyUnivSvpPrep* ppol,
                  const PolyBiv* a)
{
	CHECK_RING(module, a);
	return module->vt.biv_svp(module, res, res_size, ppol, a);
}

int pvdai_biv_dft_svp(const PvdaBackend* module, BE_PolyBivDFT* res, uint64_t res_size, const BE_PolyUnivSvpPrep* ppol,
                      const BE_PolyBivDFT* a, uint64_t a_size)
{
	return module->vt.biv_dft_svp(module, res, res_size, ppol, a, a_size);
}

// =============================================
// |                                           |
// |             BE_PolyBivVmpPrep             |
// |                                           |
// =============================================

BE_PolyBivVmpPrep* pvdai_biv_prep_new(const PvdaBackend* module, uint64_t size)
{
	return module->vt.biv_prep_new(module, size);
}

void pvdai_biv_prep_free(const PvdaBackend* module, BE_PolyBivVmpPrep* a)
{
	if (!a) return;
	module->vt.biv_prep_free(module, a);
}

size_t pvdai_biv_coef_to_prep_scratch_bytes(const PvdaBackend* module, uint64_t res_size, uint64_t a_size)
{
	return module->vt.biv_coef_to_prep_scratch_bytes(module, res_size, a_size);
}

int pvdai_biv_coef_to_prep(const PvdaBackend* module, BE_PolyBivVmpPrep* res, uint64_t res_size, const PolyBiv* a,
                           PvdaScratch* scratch)
{
	CHECK_RING(module, a);
	return module->vt.biv_coef_to_prep(module, res, res_size, a, scratch);
}

// =============================================
// |                                           |
// |              BE_PolyMatVmpPrep            |
// |                                           |
// =============================================

BE_PolyMatVmpPrep* pvdai_mat_prep_new(const PvdaBackend* module, uint64_t nrows, uint64_t ncols)
{
	return module->vt.mat_prep_new(module, nrows, ncols);
}

void pvdai_mat_prep_free(const PvdaBackend* module, BE_PolyMatVmpPrep* a)
{
	if (!a) return;
	module->vt.mat_prep_free(module, a);
}

size_t pvdai_mat_coef_to_prep_scratch_bytes(const PvdaBackend* module, uint64_t nrows, uint64_t ncols)
{
	return module->vt.mat_coef_to_prep_scratch_bytes(module, nrows, ncols);
}

int pvdai_mat_coef_to_prep(const PvdaBackend* module, BE_PolyMatVmpPrep* res, const PolyBiv* a, uint64_t nrows,
                           uint64_t ncols, PvdaScratch* scratch)
{
	CHECK_RING(module, a);
	if (a->nb_limbs != nrows * ncols)
		return pvdai_log_print_error(PVDA_STATUS_SIZE_MISMATCH,
		                             "adapter: the matrix must hold exactly nrows * ncols polynomials");
	return module->vt.mat_coef_to_prep(module, res, a, nrows, ncols, scratch);
}

// =============================================
// |                                           |
// |          Vector-matrix products           |
// |                                           |
// =============================================

size_t pvdai_biv_vmp_scratch_bytes(const PvdaBackend* module, uint64_t res_size, uint64_t a_size, uint64_t nrows,
                                   uint64_t ncols)
{
	return module->vt.biv_vmp_scratch_bytes(module, res_size, a_size, nrows, ncols);
}

int pvdai_biv_vmp(const PvdaBackend* module, BE_PolyBivDFT* res, uint64_t res_size, const PolyBiv* a,
                  const BE_PolyMatVmpPrep* pmat, uint64_t nrows, uint64_t ncols, PvdaScratch* scratch)
{
	CHECK_RING(module, a);
	return module->vt.biv_vmp(module, res, res_size, a, pmat, nrows, ncols, scratch);
}

size_t pvdai_biv_dft_vmp_scratch_bytes(const PvdaBackend* module, uint64_t res_size, uint64_t a_size, uint64_t nrows,
                                       uint64_t ncols)
{
	return module->vt.biv_dft_vmp_scratch_bytes(module, res_size, a_size, nrows, ncols);
}

int pvdai_biv_dft_vmp(const PvdaBackend* module, BE_PolyBivDFT* res, uint64_t res_size, const BE_PolyBivDFT* a,
                      uint64_t a_size, const BE_PolyMatVmpPrep* pmat, uint64_t nrows, uint64_t ncols,
                      PvdaScratch* scratch)
{
	return module->vt.biv_dft_vmp(module, res, res_size, a, a_size, pmat, nrows, ncols, scratch);
}

size_t pvdai_biv_prep_vmp_scratch_bytes(const PvdaBackend* module, uint64_t res_size, uint64_t a_size, uint64_t nrows,
                                        uint64_t ncols)
{
	return module->vt.biv_prep_vmp_scratch_bytes(module, res_size, a_size, nrows, ncols);
}

int pvdai_biv_prep_vmp(const PvdaBackend* module, BE_PolyBivDFT* res, uint64_t res_size, const BE_PolyBivVmpPrep* a,
                       uint64_t a_size, const BE_PolyMatVmpPrep* pmat, uint64_t nrows, uint64_t ncols,
                       PvdaScratch* scratch)
{
	return module->vt.biv_prep_vmp(module, res, res_size, a, a_size, pmat, nrows, ncols, scratch);
}

// =============================================
// |                                           |
// |          Coefficient arithmetic           |
// |                                           |
// =============================================

size_t pvdai_biv_normalize_scratch_bytes(const PvdaBackend* module)
{
	return module->vt.biv_normalize_scratch_bytes(module);
}

int pvdai_biv_normalize(const PvdaBackend* module, uint64_t log2_base, PolyBiv* res, const PolyBiv* a,
                        PvdaScratch* scratch)
{
	CHECK_RING(module, res);
	CHECK_RING(module, a);
	return module->vt.biv_normalize(module, log2_base, res, a, scratch);
}

size_t pvdai_univ_mul_scratch_bytes(const PvdaBackend* module) { return module->vt.univ_mul_scratch_bytes(module); }

int pvdai_univ_mul(const PvdaBackend* module, PolyUnivZnx* res, const PolyUnivZnx* a, const PolyUnivZnx* b,
                   PvdaScratch* scratch)
{
	return module->vt.univ_mul(module, res, a, b, scratch);
}

int pvdai_biv_neg(const PvdaBackend* module, PolyBiv* res, const PolyBiv* a)
{
	CHECK_RING(module, res);
	CHECK_RING(module, a);
	return module->vt.biv_neg(module, res, a);
}

int pvdai_biv_add(const PvdaBackend* module, PolyBiv* res, const PolyBiv* a, const PolyBiv* b)
{
	CHECK_RING(module, res);
	CHECK_RING(module, a);
	CHECK_RING(module, b);
	return module->vt.biv_add(module, res, a, b);
}

int pvdai_biv_sub(const PvdaBackend* module, PolyBiv* res, const PolyBiv* a, const PolyBiv* b)
{
	CHECK_RING(module, res);
	CHECK_RING(module, a);
	CHECK_RING(module, b);
	return module->vt.biv_sub(module, res, a, b);
}

int pvdai_univ_automorphism(const PvdaBackend* module, int64_t p, PolyUnivZnx* res, const PolyUnivZnx* a)
{
	return module->vt.univ_automorphism(module, p, res, a);
}

int pvdai_biv_automorphism(const PvdaBackend* module, int64_t p, PolyBiv* res, const PolyBiv* a)
{
	CHECK_RING(module, res);
	CHECK_RING(module, a);
	return module->vt.biv_automorphism(module, p, res, a);
}

int pvdai_biv_rotate(const PvdaBackend* module, int64_t p, PolyBiv* res, const PolyBiv* a)
{
	CHECK_RING(module, res);
	CHECK_RING(module, a);
	return module->vt.biv_rotate(module, p, res, a);
}
