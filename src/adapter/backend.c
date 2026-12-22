#include "pvda/adapter/backend.h"

#include <stdint.h>
#include <stdlib.h>
#include <string.h>

#include "adapter/backend_internal.h"
#include "adapter/backend_private.h"
#include "common/compat_internal.h"
#include "common/error_internal.h"
#include "common/log_internal.h"

// Rejects a PvdaBivView of another ring dimension or of another backend.
#define CHECK_RING(module, biv)                                                                              \
	do                                                                                                       \
	{                                                                                                        \
		if ((biv)->nn != (module)->nn)                                                                       \
			return pvdai_log_print_error(PVDA_STATUS_SIZE_MISMATCH,                                          \
			                             "adapter: ring dimension of the input does not match the backend"); \
		if ((biv)->backend != (module))                                                                      \
			return pvdai_log_print_error(PVDA_STATUS_INVALID_ARGUMENT,                                       \
			                             "adapter: the input belongs to another backend");                   \
	} while (0)

// Rejects a univariate polynomial of another ring dimension.
#define CHECK_UNIV(module, a)                                                                                \
	do                                                                                                       \
	{                                                                                                        \
		if ((a)->nn != (module)->nn)                                                                         \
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
	module->nn = nn;
	return module;
}

void pvda_backend_free(PvdaBackend* module)
{
	if (!module) return;
	if (module->vt.impl_free) module->vt.impl_free(module->impl);
	free(module);
}

uint64_t pvda_backend_get_nn(const PvdaBackend* module) { return module->nn; }

// =============================================
// |                                           |
// |           Coefficient memory              |
// |                                           |
// =============================================

int64_t* pvdai_biv_mem_new(const PvdaBackend* module, uint64_t nb_limbs)
{
	if (nb_limbs == 0 || nb_limbs > SIZE_MAX / sizeof(int64_t) / module->nn) return NULL;
	return module->vt.biv_mem_new(module, nb_limbs);
}

void pvdai_biv_mem_free(const PvdaBackend* module, int64_t* ptr)
{
	if (!ptr) return;
	module->vt.biv_mem_free(module, ptr);
}

void pvdai_biv_mem_free_secure(const PvdaBackend* module, int64_t* ptr, uint64_t nb_limbs)
{
	if (!ptr) return;
	module->vt.biv_mem_zero_secure(module, ptr, nb_limbs);
	module->vt.biv_mem_free(module, ptr);
}

/** @brief res = a through a host buffer, res belonging to module and a to another backend. */
static int copy_from_other_backend(const PvdaBackend* module, const PvdaBivView* res, const PvdaBivView* a)
{
	PvdaStatus status = PVDA_STATUS_OK;
	int64_t* buf      = NULL;
	CHECK_RING(a->backend, a);
	if (a->nn != res->nn)
		return pvdai_log_print_error(PVDA_STATUS_SIZE_MISMATCH, "adapter: the backends have different ring dimensions");
	if (res->nb_limbs == 0) return PVDA_STATUS_OK;
	PvdaBivView head = *a;
	if (head.nb_limbs > res->nb_limbs) head.nb_limbs = res->nb_limbs;
	buf = calloc(res->nb_limbs * res->nn, sizeof(int64_t));
	PVDA_TRY_ALLOC(buf);
	PVDA_TRY(a->backend->vt.biv_store(a->backend, buf, &head));
	PVDA_TRY(module->vt.biv_load(module, res, buf));
cleanup:
	free(buf);
	return status;
}

int pvdai_biv_copy(const PvdaBackend* module, const PvdaBivView* res, const PvdaBivView* a)
{
	CHECK_RING(module, res);
	if (a->backend && a->backend != module) return copy_from_other_backend(module, res, a);
	CHECK_RING(module, a);
	return module->vt.biv_copy(module, res, a);
}

int pvdai_biv_zero(const PvdaBackend* module, const PvdaBivView* res)
{
	CHECK_RING(module, res);
	return module->vt.biv_zero(module, res);
}

int pvdai_biv_load(const PvdaBackend* module, const PvdaBivView* res, const int64_t* src)
{
	CHECK_RING(module, res);
	return module->vt.biv_load(module, res, src);
}

int pvdai_biv_store(const PvdaBackend* module, int64_t* dst, const PvdaBivView* a)
{
	CHECK_RING(module, a);
	return module->vt.biv_store(module, dst, a);
}

int64_t* pvdai_host_biv_mem_new(const PvdaBackend* module, uint64_t nb_limbs)
{
	size_t bytes = nb_limbs * module->nn * sizeof(int64_t);
	int64_t* ptr = pvdai_mem_new_aligned(64, bytes);
	if (ptr) memset(ptr, 0, bytes);
	return ptr;
}

void pvdai_host_biv_mem_free(const PvdaBackend* module, int64_t* ptr)
{
	(void)module;
	pvdai_mem_free_aligned(ptr);
}

void pvdai_host_biv_mem_zero_secure(const PvdaBackend* module, int64_t* ptr, uint64_t nb_limbs)
{
	pvdai_mem_zero_secure(ptr, nb_limbs * module->nn * sizeof(int64_t));
}

int pvdai_host_biv_copy(const PvdaBackend* module, const PvdaBivView* res, const PvdaBivView* a)
{
	size_t bytes = module->nn * sizeof(int64_t);
	if (res->ptr == a->ptr && res->stride == a->stride)
	{
		for (uint64_t i = a->nb_limbs; i < res->nb_limbs; ++i) memset(res->ptr + (int64_t)i * res->stride, 0, bytes);
		return 0;
	}
	for (uint64_t i = 0; i < res->nb_limbs; ++i)
	{
		int64_t* dst = res->ptr + (int64_t)i * res->stride;
		if (i < a->nb_limbs)
			memmove(dst, a->ptr + (int64_t)i * a->stride, bytes);
		else
			memset(dst, 0, bytes);
	}
	return 0;
}

int pvdai_host_biv_zero(const PvdaBackend* module, const PvdaBivView* res)
{
	for (uint64_t i = 0; i < res->nb_limbs; ++i)
		memset(res->ptr + (int64_t)i * res->stride, 0, module->nn * sizeof(int64_t));
	return 0;
}

int pvdai_host_biv_load(const PvdaBackend* module, const PvdaBivView* res, const int64_t* src)
{
	for (uint64_t i = 0; i < res->nb_limbs; ++i)
		memcpy(res->ptr + (int64_t)i * res->stride, src + i * module->nn, module->nn * sizeof(int64_t));
	return 0;
}

int pvdai_host_biv_store(const PvdaBackend* module, int64_t* dst, const PvdaBivView* a)
{
	for (uint64_t i = 0; i < a->nb_limbs; ++i)
		memcpy(dst + i * module->nn, a->ptr + (int64_t)i * a->stride, module->nn * sizeof(int64_t));
	return 0;
}

// =============================================
// |                                           |
// |              PvdaZnxDft            |
// |                                           |
// =============================================

PvdaZnxDft* pvdai_znx_dft_new(const PvdaBackend* module) { return module->vt.znx_dft_new(module); }

void pvdai_znx_dft_free(const PvdaBackend* module, PvdaZnxDft* a)
{
	if (!a) return;
	module->vt.znx_dft_free(module, a);
}

void pvdai_znx_dft_free_secure(const PvdaBackend* module, PvdaZnxDft* a)
{
	if (!a) return;
	module->vt.biv_dft_zero_secure(module, module->vt.znx_dft_view(module, a), 1);
	module->vt.znx_dft_free(module, a);
}

int pvdai_znx_coef_to_dft(const PvdaBackend* module, PvdaZnxDft* res, const PvdaZnx* a)
{
	CHECK_UNIV(module, a);
	return module->vt.znx_coef_to_dft(module, res, a);
}

size_t pvdai_znx_dft_to_coef_scratch_bytes(const PvdaBackend* module)
{
	return module->vt.znx_dft_to_coef_scratch_bytes(module);
}

int pvdai_znx_dft_to_coef(const PvdaBackend* module, PvdaZnx* res, const PvdaZnxDft* a, PvdaScratch* scratch)
{
	CHECK_UNIV(module, res);
	return module->vt.znx_dft_to_coef(module, res, a, scratch);
}

PvdaBivDft* pvdai_znx_dft_view(const PvdaBackend* module, PvdaZnxDft* a) { return module->vt.znx_dft_view(module, a); }

const PvdaBivDft* pvdai_znx_dft_view_const(const PvdaBackend* module, const PvdaZnxDft* a)
{
	return module->vt.znx_dft_view_const(module, a);
}

// =============================================
// |                                           |
// |             PvdaZnxPrep            |
// |                                           |
// =============================================

PvdaZnxPrep* pvdai_znx_prep_new(const PvdaBackend* module) { return module->vt.znx_prep_new(module); }

void pvdai_znx_prep_free(const PvdaBackend* module, PvdaZnxPrep* a)
{
	if (!a) return;
	module->vt.znx_prep_free(module, a);
}

void pvdai_znx_prep_free_secure(const PvdaBackend* module, PvdaZnxPrep* a)
{
	if (!a) return;
	module->vt.znx_prep_zero_secure(module, a);
	module->vt.znx_prep_free(module, a);
}

int pvdai_znx_coef_to_prep(const PvdaBackend* module, PvdaZnxPrep* res, const PvdaZnx* a)
{
	CHECK_UNIV(module, a);
	return module->vt.znx_coef_to_prep(module, res, a);
}

// =============================================
// |                                           |
// |                PvdaBivDft              |
// |                                           |
// =============================================

PvdaBivDft* pvdai_biv_dft_new(const PvdaBackend* module, uint64_t size) { return module->vt.biv_dft_new(module, size); }

void pvdai_biv_dft_free(const PvdaBackend* module, PvdaBivDft* a)
{
	if (!a) return;
	module->vt.biv_dft_free(module, a);
}

void pvdai_biv_dft_free_secure(const PvdaBackend* module, PvdaBivDft* a, uint64_t size)
{
	if (!a) return;
	module->vt.biv_dft_zero_secure(module, a, size);
	module->vt.biv_dft_free(module, a);
}

int pvdai_biv_coef_to_dft(const PvdaBackend* module, PvdaBivDft* res, const PvdaBivView* a, uint64_t res_size)
{
	CHECK_RING(module, a);
	return module->vt.biv_coef_to_dft(module, res, res_size, a);
}

size_t pvdai_biv_dft_to_coef_scratch_bytes(const PvdaBackend* module)
{
	return module->vt.biv_dft_to_coef_scratch_bytes(module);
}

int pvdai_biv_dft_to_coef(const PvdaBackend* module, const PvdaBivView* res, const PvdaBivDft* a, uint64_t a_size,
                          PvdaScratch* scratch)
{
	CHECK_RING(module, res);
	return module->vt.biv_dft_to_coef(module, res, a, a_size, scratch);
}

PvdaBivDft* pvdai_biv_dft_view(const PvdaBackend* module, PvdaBivDft* a, uint64_t offset)
{
	return module->vt.biv_dft_view(module, a, offset);
}

const PvdaBivDft* pvdai_biv_dft_view_const(const PvdaBackend* module, const PvdaBivDft* a, uint64_t offset)
{
	return module->vt.biv_dft_view_const(module, a, offset);
}

int pvdai_biv_dft_add(const PvdaBackend* module, PvdaBivDft* res, uint64_t res_size, const PvdaBivDft* a,
                      uint64_t a_size, const PvdaBivDft* b, uint64_t b_size)
{
	return module->vt.biv_dft_add(module, res, res_size, a, a_size, b, b_size);
}

// =============================================
// |                                           |
// |          Scalar-vector products           |
// |                                           |
// =============================================

int pvdai_biv_svp(const PvdaBackend* module, PvdaBivDft* res, uint64_t res_size, const PvdaZnxPrep* ppol,
                  const PvdaBivView* a)
{
	CHECK_RING(module, a);
	return module->vt.biv_svp(module, res, res_size, ppol, a);
}

int pvdai_biv_dft_svp(const PvdaBackend* module, PvdaBivDft* res, uint64_t res_size, const PvdaZnxPrep* ppol,
                      const PvdaBivDft* a, uint64_t a_size)
{
	return module->vt.biv_dft_svp(module, res, res_size, ppol, a, a_size);
}

// =============================================
// |                                           |
// |             PvdaBivPrep             |
// |                                           |
// =============================================

PvdaBivPrep* pvdai_biv_prep_new(const PvdaBackend* module, uint64_t size)
{
	return module->vt.biv_prep_new(module, size);
}

void pvdai_biv_prep_free(const PvdaBackend* module, PvdaBivPrep* a)
{
	if (!a) return;
	module->vt.biv_prep_free(module, a);
}

size_t pvdai_biv_coef_to_prep_scratch_bytes(const PvdaBackend* module, uint64_t res_size, uint64_t a_size)
{
	return module->vt.biv_coef_to_prep_scratch_bytes(module, res_size, a_size);
}

int pvdai_biv_coef_to_prep(const PvdaBackend* module, PvdaBivPrep* res, const PvdaBivView* a, uint64_t res_size,
                           PvdaScratch* scratch)
{
	CHECK_RING(module, a);
	return module->vt.biv_coef_to_prep(module, res, res_size, a, scratch);
}

// =============================================
// |                                           |
// |              PvdaMatPrep            |
// |                                           |
// =============================================

PvdaMatPrep* pvdai_mat_prep_new(const PvdaBackend* module, uint64_t nrows, uint64_t ncols)
{
	return module->vt.mat_prep_new(module, nrows, ncols);
}

void pvdai_mat_prep_free(const PvdaBackend* module, PvdaMatPrep* a)
{
	if (!a) return;
	module->vt.mat_prep_free(module, a);
}

size_t pvdai_mat_coef_to_prep_scratch_bytes(const PvdaBackend* module, uint64_t nrows, uint64_t ncols)
{
	return module->vt.mat_coef_to_prep_scratch_bytes(module, nrows, ncols);
}

int pvdai_mat_coef_to_prep(const PvdaBackend* module, PvdaMatPrep* res, const PvdaBivView* a, uint64_t nrows,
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

int pvdai_biv_vmp(const PvdaBackend* module, PvdaBivDft* res, uint64_t res_size, const PvdaBivView* a,
                  const PvdaMatPrep* pmat, uint64_t nrows, uint64_t ncols, PvdaScratch* scratch)
{
	CHECK_RING(module, a);
	return module->vt.biv_vmp(module, res, res_size, a, pmat, nrows, ncols, scratch);
}

size_t pvdai_biv_dft_vmp_scratch_bytes(const PvdaBackend* module, uint64_t res_size, uint64_t a_size, uint64_t nrows,
                                       uint64_t ncols)
{
	return module->vt.biv_dft_vmp_scratch_bytes(module, res_size, a_size, nrows, ncols);
}

int pvdai_biv_dft_vmp(const PvdaBackend* module, PvdaBivDft* res, uint64_t res_size, const PvdaBivDft* a,
                      uint64_t a_size, const PvdaMatPrep* pmat, uint64_t nrows, uint64_t ncols, PvdaScratch* scratch)
{
	return module->vt.biv_dft_vmp(module, res, res_size, a, a_size, pmat, nrows, ncols, scratch);
}

size_t pvdai_biv_prep_vmp_scratch_bytes(const PvdaBackend* module, uint64_t res_size, uint64_t a_size, uint64_t nrows,
                                        uint64_t ncols)
{
	return module->vt.biv_prep_vmp_scratch_bytes(module, res_size, a_size, nrows, ncols);
}

int pvdai_biv_prep_vmp(const PvdaBackend* module, PvdaBivDft* res, uint64_t res_size, const PvdaBivPrep* a,
                       uint64_t a_size, const PvdaMatPrep* pmat, uint64_t nrows, uint64_t ncols, PvdaScratch* scratch)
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

int pvdai_biv_normalize(const PvdaBackend* module, uint64_t log2_base, const PvdaBivView* res, const PvdaBivView* a,
                        PvdaScratch* scratch)
{
	CHECK_RING(module, res);
	CHECK_RING(module, a);
	return module->vt.biv_normalize(module, log2_base, res, a, scratch);
}

size_t pvdai_znx_mul_scratch_bytes(const PvdaBackend* module) { return module->vt.znx_mul_scratch_bytes(module); }

int pvdai_znx_mul(const PvdaBackend* module, PvdaZnx* res, const PvdaZnx* a, const PvdaZnx* b, PvdaScratch* scratch)
{
	CHECK_UNIV(module, res);
	CHECK_UNIV(module, a);
	CHECK_UNIV(module, b);
	return module->vt.znx_mul(module, res, a, b, scratch);
}

int pvdai_biv_neg(const PvdaBackend* module, const PvdaBivView* res, const PvdaBivView* a)
{
	CHECK_RING(module, res);
	CHECK_RING(module, a);
	return module->vt.biv_neg(module, res, a);
}

int pvdai_biv_add(const PvdaBackend* module, const PvdaBivView* res, const PvdaBivView* a, const PvdaBivView* b)
{
	CHECK_RING(module, res);
	CHECK_RING(module, a);
	CHECK_RING(module, b);
	return module->vt.biv_add(module, res, a, b);
}

int pvdai_biv_sub(const PvdaBackend* module, const PvdaBivView* res, const PvdaBivView* a, const PvdaBivView* b)
{
	CHECK_RING(module, res);
	CHECK_RING(module, a);
	CHECK_RING(module, b);
	return module->vt.biv_sub(module, res, a, b);
}

int pvdai_znx_automorphism(const PvdaBackend* module, PvdaZnx* res, const PvdaZnx* a, int64_t p)
{
	CHECK_UNIV(module, res);
	CHECK_UNIV(module, a);
	return module->vt.znx_automorphism(module, p, res, a);
}

int pvdai_biv_automorphism(const PvdaBackend* module, const PvdaBivView* res, const PvdaBivView* a, int64_t p)
{
	CHECK_RING(module, res);
	CHECK_RING(module, a);
	return module->vt.biv_automorphism(module, p, res, a);
}

int pvdai_biv_rotate(const PvdaBackend* module, const PvdaBivView* res, const PvdaBivView* a, int64_t p)
{
	CHECK_RING(module, res);
	CHECK_RING(module, a);
	return module->vt.biv_rotate(module, p, res, a);
}
