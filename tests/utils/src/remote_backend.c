#include "remote_backend.h"

#include <stddef.h>
#include <stdint.h>

#include "adapter/backend_private.h"
#include "pvda/adapter/backend.h"
#include "pvda/types/poly.h"

// The implementation state is a spqlios backend. A remote address is the address of the spqlios backend plus an offset
// that leaves the address space of a process on 64-bit systems.

#define REMOTE_OFFSET (UINT64_C(1) << 52)

static PvdaBackend* inner(const PvdaBackend* module) { return module->impl; }

static void* to_remote(const void* ptr) { return ptr ? (void*)((uintptr_t)ptr + REMOTE_OFFSET) : NULL; }

static void* to_local(const void* ptr) { return ptr ? (void*)((uintptr_t)ptr - REMOTE_OFFSET) : NULL; }

static PvdaBivView to_local_view(const PvdaBivView* a)
{
	PvdaBivView res = *a;
	res.backend     = inner(a->backend);
	res.ptr         = to_local(a->ptr);
	return res;
}

static void remote_impl_free(void* impl) { pvda_backend_free(impl); }

static int64_t* remote_biv_mem_new(const PvdaBackend* module, uint64_t nb_limbs)
{
	return to_remote(inner(module)->vt.biv_mem_new(inner(module), nb_limbs));
}

static void remote_biv_mem_free(const PvdaBackend* module, int64_t* ptr)
{
	inner(module)->vt.biv_mem_free(inner(module), to_local(ptr));
}

static void remote_biv_mem_zero_secure(const PvdaBackend* module, int64_t* ptr, uint64_t nb_limbs)
{
	inner(module)->vt.biv_mem_zero_secure(inner(module), to_local(ptr), nb_limbs);
}

static int remote_biv_copy(const PvdaBackend* module, const PvdaBivView* res, const PvdaBivView* a)
{
	const PvdaBivView local_res = to_local_view(res);
	const PvdaBivView local_a   = to_local_view(a);
	return inner(module)->vt.biv_copy(inner(module), &local_res, &local_a);
}

static int remote_biv_zero(const PvdaBackend* module, const PvdaBivView* res)
{
	const PvdaBivView local_res = to_local_view(res);
	return inner(module)->vt.biv_zero(inner(module), &local_res);
}

static int remote_biv_load(const PvdaBackend* module, const PvdaBivView* res, const int64_t* src)
{
	const PvdaBivView local_res = to_local_view(res);
	return inner(module)->vt.biv_load(inner(module), &local_res, src);
}

static int remote_biv_store(const PvdaBackend* module, int64_t* dst, const PvdaBivView* a)
{
	const PvdaBivView local_a = to_local_view(a);
	return inner(module)->vt.biv_store(inner(module), dst, &local_a);
}

static PvdaZnxDft* remote_znx_dft_new(const PvdaBackend* module)
{
	return to_remote(inner(module)->vt.znx_dft_new(inner(module)));
}

static void remote_znx_dft_free(const PvdaBackend* module, PvdaZnxDft* a)
{
	inner(module)->vt.znx_dft_free(inner(module), to_local(a));
}

static int remote_znx_coef_to_dft(const PvdaBackend* module, PvdaZnxDft* res, const PvdaZnx* a)
{
	return inner(module)->vt.znx_coef_to_dft(inner(module), to_local(res), a);
}

static size_t remote_znx_dft_to_coef_scratch_bytes(const PvdaBackend* module)
{
	return inner(module)->vt.znx_dft_to_coef_scratch_bytes(inner(module));
}

static int remote_znx_dft_to_coef(const PvdaBackend* module, PvdaZnx* res, const PvdaZnxDft* a, PvdaScratch* scratch)
{
	return inner(module)->vt.znx_dft_to_coef(inner(module), res, to_local(a), scratch);
}

static PvdaBivDft* remote_znx_dft_view(const PvdaBackend* module, PvdaZnxDft* a)
{
	return to_remote(inner(module)->vt.znx_dft_view(inner(module), to_local(a)));
}

static const PvdaBivDft* remote_znx_dft_view_const(const PvdaBackend* module, const PvdaZnxDft* a)
{
	return to_remote(inner(module)->vt.znx_dft_view_const(inner(module), to_local(a)));
}

static PvdaZnxPrep* remote_znx_prep_new(const PvdaBackend* module)
{
	return to_remote(inner(module)->vt.znx_prep_new(inner(module)));
}

static void remote_znx_prep_free(const PvdaBackend* module, PvdaZnxPrep* a)
{
	inner(module)->vt.znx_prep_free(inner(module), to_local(a));
}

static void remote_znx_prep_zero_secure(const PvdaBackend* module, PvdaZnxPrep* a)
{
	inner(module)->vt.znx_prep_zero_secure(inner(module), to_local(a));
}

static int remote_znx_coef_to_prep(const PvdaBackend* module, PvdaZnxPrep* res, const PvdaZnx* a)
{
	return inner(module)->vt.znx_coef_to_prep(inner(module), to_local(res), a);
}

static PvdaBivDft* remote_biv_dft_new(const PvdaBackend* module, uint64_t size)
{
	return to_remote(inner(module)->vt.biv_dft_new(inner(module), size));
}

static void remote_biv_dft_free(const PvdaBackend* module, PvdaBivDft* a)
{
	inner(module)->vt.biv_dft_free(inner(module), to_local(a));
}

static void remote_biv_dft_zero_secure(const PvdaBackend* module, PvdaBivDft* a, uint64_t size)
{
	inner(module)->vt.biv_dft_zero_secure(inner(module), to_local(a), size);
}

static int remote_biv_coef_to_dft(const PvdaBackend* module, PvdaBivDft* res, uint64_t res_size, const PvdaBivView* a)
{
	const PvdaBivView local_a = to_local_view(a);
	return inner(module)->vt.biv_coef_to_dft(inner(module), to_local(res), res_size, &local_a);
}

static size_t remote_biv_dft_to_coef_scratch_bytes(const PvdaBackend* module)
{
	return inner(module)->vt.biv_dft_to_coef_scratch_bytes(inner(module));
}

static int remote_biv_dft_to_coef(const PvdaBackend* module, const PvdaBivView* res, const PvdaBivDft* a,
                                  uint64_t a_size, PvdaScratch* scratch)
{
	const PvdaBivView local_res = to_local_view(res);
	return inner(module)->vt.biv_dft_to_coef(inner(module), &local_res, to_local(a), a_size, scratch);
}

static PvdaBivDft* remote_biv_dft_view(const PvdaBackend* module, PvdaBivDft* a, uint64_t offset)
{
	return to_remote(inner(module)->vt.biv_dft_view(inner(module), to_local(a), offset));
}

static const PvdaBivDft* remote_biv_dft_view_const(const PvdaBackend* module, const PvdaBivDft* a, uint64_t offset)
{
	return to_remote(inner(module)->vt.biv_dft_view_const(inner(module), to_local(a), offset));
}

static int remote_biv_dft_add(const PvdaBackend* module, PvdaBivDft* res, uint64_t res_size, const PvdaBivDft* a,
                              uint64_t a_size, const PvdaBivDft* b, uint64_t b_size)
{
	return inner(module)->vt.biv_dft_add(inner(module), to_local(res), res_size, to_local(a), a_size, to_local(b),
	                                     b_size);
}

static int remote_biv_svp(const PvdaBackend* module, PvdaBivDft* res, uint64_t res_size, const PvdaZnxPrep* ppol,
                          const PvdaBivView* a)
{
	const PvdaBivView local_a = to_local_view(a);
	return inner(module)->vt.biv_svp(inner(module), to_local(res), res_size, to_local(ppol), &local_a);
}

static int remote_biv_dft_svp(const PvdaBackend* module, PvdaBivDft* res, uint64_t res_size, const PvdaZnxPrep* ppol,
                              const PvdaBivDft* a, uint64_t a_size)
{
	return inner(module)->vt.biv_dft_svp(inner(module), to_local(res), res_size, to_local(ppol), to_local(a), a_size);
}

static PvdaBivPrep* remote_biv_prep_new(const PvdaBackend* module, uint64_t size)
{
	return to_remote(inner(module)->vt.biv_prep_new(inner(module), size));
}

static void remote_biv_prep_free(const PvdaBackend* module, PvdaBivPrep* a)
{
	inner(module)->vt.biv_prep_free(inner(module), to_local(a));
}

static size_t remote_biv_coef_to_prep_scratch_bytes(const PvdaBackend* module, uint64_t res_size, uint64_t a_size)
{
	return inner(module)->vt.biv_coef_to_prep_scratch_bytes(inner(module), res_size, a_size);
}

static int remote_biv_coef_to_prep(const PvdaBackend* module, PvdaBivPrep* res, uint64_t res_size, const PvdaBivView* a,
                                   PvdaScratch* scratch)
{
	const PvdaBivView local_a = to_local_view(a);
	return inner(module)->vt.biv_coef_to_prep(inner(module), to_local(res), res_size, &local_a, scratch);
}

static PvdaMatPrep* remote_mat_prep_new(const PvdaBackend* module, uint64_t nrows, uint64_t ncols)
{
	return to_remote(inner(module)->vt.mat_prep_new(inner(module), nrows, ncols));
}

static void remote_mat_prep_free(const PvdaBackend* module, PvdaMatPrep* a)
{
	inner(module)->vt.mat_prep_free(inner(module), to_local(a));
}

static size_t remote_mat_coef_to_prep_scratch_bytes(const PvdaBackend* module, uint64_t nrows, uint64_t ncols)
{
	return inner(module)->vt.mat_coef_to_prep_scratch_bytes(inner(module), nrows, ncols);
}

static int remote_mat_coef_to_prep(const PvdaBackend* module, PvdaMatPrep* res, const PvdaBivView* a, uint64_t nrows,
                                   uint64_t ncols, PvdaScratch* scratch)
{
	const PvdaBivView local_a = to_local_view(a);
	return inner(module)->vt.mat_coef_to_prep(inner(module), to_local(res), &local_a, nrows, ncols, scratch);
}

static size_t remote_biv_vmp_scratch_bytes(const PvdaBackend* module, uint64_t res_size, uint64_t a_size,
                                           uint64_t nrows, uint64_t ncols)
{
	return inner(module)->vt.biv_vmp_scratch_bytes(inner(module), res_size, a_size, nrows, ncols);
}

static int remote_biv_vmp(const PvdaBackend* module, PvdaBivDft* res, uint64_t res_size, const PvdaBivView* a,
                          const PvdaMatPrep* pmat, uint64_t nrows, uint64_t ncols, PvdaScratch* scratch)
{
	const PvdaBivView local_a = to_local_view(a);
	return inner(module)->vt.biv_vmp(inner(module), to_local(res), res_size, &local_a, to_local(pmat), nrows, ncols,
	                                 scratch);
}

static size_t remote_biv_dft_vmp_scratch_bytes(const PvdaBackend* module, uint64_t res_size, uint64_t a_size,
                                               uint64_t nrows, uint64_t ncols)
{
	return inner(module)->vt.biv_dft_vmp_scratch_bytes(inner(module), res_size, a_size, nrows, ncols);
}

static int remote_biv_dft_vmp(const PvdaBackend* module, PvdaBivDft* res, uint64_t res_size, const PvdaBivDft* a,
                              uint64_t a_size, const PvdaMatPrep* pmat, uint64_t nrows, uint64_t ncols,
                              PvdaScratch* scratch)
{
	return inner(module)->vt.biv_dft_vmp(inner(module), to_local(res), res_size, to_local(a), a_size, to_local(pmat),
	                                     nrows, ncols, scratch);
}

static size_t remote_biv_prep_vmp_scratch_bytes(const PvdaBackend* module, uint64_t res_size, uint64_t a_size,
                                                uint64_t nrows, uint64_t ncols)
{
	return inner(module)->vt.biv_prep_vmp_scratch_bytes(inner(module), res_size, a_size, nrows, ncols);
}

static int remote_biv_prep_vmp(const PvdaBackend* module, PvdaBivDft* res, uint64_t res_size, const PvdaBivPrep* a,
                               uint64_t a_size, const PvdaMatPrep* pmat, uint64_t nrows, uint64_t ncols,
                               PvdaScratch* scratch)
{
	return inner(module)->vt.biv_prep_vmp(inner(module), to_local(res), res_size, to_local(a), a_size, to_local(pmat),
	                                      nrows, ncols, scratch);
}

static size_t remote_biv_normalize_scratch_bytes(const PvdaBackend* module)
{
	return inner(module)->vt.biv_normalize_scratch_bytes(inner(module));
}

static int remote_biv_normalize(const PvdaBackend* module, uint64_t log2_base, const PvdaBivView* res,
                                const PvdaBivView* a, PvdaScratch* scratch)
{
	const PvdaBivView local_res = to_local_view(res);
	const PvdaBivView local_a   = to_local_view(a);
	return inner(module)->vt.biv_normalize(inner(module), log2_base, &local_res, &local_a, scratch);
}

static size_t remote_znx_mul_scratch_bytes(const PvdaBackend* module)
{
	return inner(module)->vt.znx_mul_scratch_bytes(inner(module));
}

static int remote_znx_mul(const PvdaBackend* module, PvdaZnx* res, const PvdaZnx* a, const PvdaZnx* b,
                          PvdaScratch* scratch)
{
	return inner(module)->vt.znx_mul(inner(module), res, a, b, scratch);
}

static int remote_biv_neg(const PvdaBackend* module, const PvdaBivView* res, const PvdaBivView* a)
{
	const PvdaBivView local_res = to_local_view(res);
	const PvdaBivView local_a   = to_local_view(a);
	return inner(module)->vt.biv_neg(inner(module), &local_res, &local_a);
}

static int remote_biv_add(const PvdaBackend* module, const PvdaBivView* res, const PvdaBivView* a, const PvdaBivView* b)
{
	const PvdaBivView local_res = to_local_view(res);
	const PvdaBivView local_a   = to_local_view(a);
	const PvdaBivView local_b   = to_local_view(b);
	return inner(module)->vt.biv_add(inner(module), &local_res, &local_a, &local_b);
}

static int remote_biv_sub(const PvdaBackend* module, const PvdaBivView* res, const PvdaBivView* a, const PvdaBivView* b)
{
	const PvdaBivView local_res = to_local_view(res);
	const PvdaBivView local_a   = to_local_view(a);
	const PvdaBivView local_b   = to_local_view(b);
	return inner(module)->vt.biv_sub(inner(module), &local_res, &local_a, &local_b);
}

static int remote_znx_automorphism(const PvdaBackend* module, int64_t p, PvdaZnx* res, const PvdaZnx* a)
{
	return inner(module)->vt.znx_automorphism(inner(module), p, res, a);
}

static int remote_biv_automorphism(const PvdaBackend* module, int64_t p, const PvdaBivView* res, const PvdaBivView* a)
{
	const PvdaBivView local_res = to_local_view(res);
	const PvdaBivView local_a   = to_local_view(a);
	return inner(module)->vt.biv_automorphism(inner(module), p, &local_res, &local_a);
}

static int remote_biv_rotate(const PvdaBackend* module, int64_t p, const PvdaBivView* res, const PvdaBivView* a)
{
	const PvdaBivView local_res = to_local_view(res);
	const PvdaBivView local_a   = to_local_view(a);
	return inner(module)->vt.biv_rotate(inner(module), p, &local_res, &local_a);
}

PvdaBackend* pvda_test_backend_new_remote(uint64_t nn)
{
	PvdaBackend* module = pvdai_backend_new(nn);
	if (!module) return NULL;
	module->impl = pvda_backend_new_spqlios(nn);
	if (!module->impl)
	{
		pvda_backend_free(module);
		return NULL;
	}

	PvdaVirtualTable* vt               = &module->vt;
	vt->impl_free                      = remote_impl_free;
	vt->biv_mem_new                    = remote_biv_mem_new;
	vt->biv_mem_free                   = remote_biv_mem_free;
	vt->biv_mem_zero_secure            = remote_biv_mem_zero_secure;
	vt->biv_copy                       = remote_biv_copy;
	vt->biv_zero                       = remote_biv_zero;
	vt->biv_load                       = remote_biv_load;
	vt->biv_store                      = remote_biv_store;
	vt->znx_dft_new                    = remote_znx_dft_new;
	vt->znx_dft_free                   = remote_znx_dft_free;
	vt->znx_coef_to_dft                = remote_znx_coef_to_dft;
	vt->znx_dft_to_coef_scratch_bytes  = remote_znx_dft_to_coef_scratch_bytes;
	vt->znx_dft_to_coef                = remote_znx_dft_to_coef;
	vt->znx_dft_view                   = remote_znx_dft_view;
	vt->znx_dft_view_const             = remote_znx_dft_view_const;
	vt->znx_prep_new                   = remote_znx_prep_new;
	vt->znx_prep_free                  = remote_znx_prep_free;
	vt->znx_prep_zero_secure           = remote_znx_prep_zero_secure;
	vt->znx_coef_to_prep               = remote_znx_coef_to_prep;
	vt->biv_dft_new                    = remote_biv_dft_new;
	vt->biv_dft_free                   = remote_biv_dft_free;
	vt->biv_dft_zero_secure            = remote_biv_dft_zero_secure;
	vt->biv_coef_to_dft                = remote_biv_coef_to_dft;
	vt->biv_dft_to_coef_scratch_bytes  = remote_biv_dft_to_coef_scratch_bytes;
	vt->biv_dft_to_coef                = remote_biv_dft_to_coef;
	vt->biv_dft_view                   = remote_biv_dft_view;
	vt->biv_dft_view_const             = remote_biv_dft_view_const;
	vt->biv_dft_add                    = remote_biv_dft_add;
	vt->biv_svp                        = remote_biv_svp;
	vt->biv_dft_svp                    = remote_biv_dft_svp;
	vt->biv_prep_new                   = remote_biv_prep_new;
	vt->biv_prep_free                  = remote_biv_prep_free;
	vt->biv_coef_to_prep_scratch_bytes = remote_biv_coef_to_prep_scratch_bytes;
	vt->biv_coef_to_prep               = remote_biv_coef_to_prep;
	vt->mat_prep_new                   = remote_mat_prep_new;
	vt->mat_prep_free                  = remote_mat_prep_free;
	vt->mat_coef_to_prep_scratch_bytes = remote_mat_coef_to_prep_scratch_bytes;
	vt->mat_coef_to_prep               = remote_mat_coef_to_prep;
	vt->biv_vmp_scratch_bytes          = remote_biv_vmp_scratch_bytes;
	vt->biv_vmp                        = remote_biv_vmp;
	vt->biv_dft_vmp_scratch_bytes      = remote_biv_dft_vmp_scratch_bytes;
	vt->biv_dft_vmp                    = remote_biv_dft_vmp;
	vt->biv_prep_vmp_scratch_bytes     = remote_biv_prep_vmp_scratch_bytes;
	vt->biv_prep_vmp                   = remote_biv_prep_vmp;
	vt->biv_normalize_scratch_bytes    = remote_biv_normalize_scratch_bytes;
	vt->biv_normalize                  = remote_biv_normalize;
	vt->znx_mul_scratch_bytes          = remote_znx_mul_scratch_bytes;
	vt->znx_mul                        = remote_znx_mul;
	vt->biv_neg                        = remote_biv_neg;
	vt->biv_add                        = remote_biv_add;
	vt->biv_sub                        = remote_biv_sub;
	vt->znx_automorphism               = remote_znx_automorphism;
	vt->biv_automorphism               = remote_biv_automorphism;
	vt->biv_rotate                     = remote_biv_rotate;
	return module;
}
