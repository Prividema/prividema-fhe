#include <stdint.h>
#include <string.h>

#include "adapter/backend_private.h"
#include "common/compat_internal.h"
#include "common/log_internal.h"
#include "common/scratch_internal.h"
#include "pvda/adapter/backend.h"
#include "vec_znx_arithmetic.h"

/*
 * Backend on spqlios-arithmetic, FFT64 module. The implementation state is the spqlios module.
 *
 * spqlios reads a vector of polynomials in the coefficient domain as (pointer, size, stride), with the stride in
 * elements: a PvdaBivView is passed as is. In FFT64, a DFT polynomial is nn contiguous doubles, and a DFT vector has no
 * stride. Prepared polynomials take nn doubles each, in a layout private to spqlios.
 */

static inline const MODULE* spq(const PvdaBackend* module) { return (const MODULE*)module->impl; }

static void spqlios_impl_free(void* impl) { delete_module_info((MODULE*)impl); }

/**
 * @brief Allocates count DFT or prepared polynomials of nn doubles, or returns NULL. The allocator of spqlios aborts the
 * program when it fails.
 */
static void* new_polys(const PvdaBackend* module, uint64_t count)
{
	if (count > SIZE_MAX / sizeof(double) / module->nn)
	{
		pvdai_log_print_error(PVDA_STATUS_ALLOC, "spqlios adapter: size out of range");
		return NULL;
	}
	return pvdai_mem_new_aligned(64, count * module->nn * sizeof(double));
}

// Takes the temporary buffer of a spqlios call from the scratch, or allocates it.
#define TAKE_TMP(tmp, bytes, scratch, mark)                                                                       \
	do                                                                                                            \
	{                                                                                                             \
		(tmp) = pvdai_scratch_take((scratch), (bytes), &(mark));                                                  \
		if (!(tmp))                                                                                               \
			return pvdai_log_print_error(PVDA_STATUS_ALLOC, "spqlios adapter: no memory for a temporary buffer"); \
	} while (0)

// =============================================
// |                                           |
// |                PvdaZnxDft                 |
// |                                           |
// =============================================

static PvdaZnxDft* spqlios_znx_dft_new(const PvdaBackend* module) { return new_polys(module, 1); }

static void spqlios_znx_dft_free(const PvdaBackend* module, PvdaZnxDft* a)
{
	(void)module;
	pvdai_mem_free_aligned(a);
}

static int spqlios_znx_coef_to_dft(const PvdaBackend* module, PvdaZnxDft* res, const PvdaZnx* a)
{
	vec_znx_dft(spq(module), (VEC_ZNX_DFT*)res, 1, a->ptr, 1, module->nn);
	return 0;
}

static size_t spqlios_znx_dft_to_coef_scratch_bytes(const PvdaBackend* module)
{
	return pvdai_scratch_bytes(vec_znx_idft_tmp_bytes(spq(module)));
}

static int spqlios_znx_dft_to_coef(const PvdaBackend* module, PvdaZnx* res, const PvdaZnxDft* a, PvdaScratch* scratch)
{
	size_t mark;
	uint8_t* tmp;
	TAKE_TMP(tmp, vec_znx_idft_tmp_bytes(spq(module)), scratch, mark);
	// FFT64: VEC_ZNX_BIG is nn contiguous int64 per polynomial, so idft writes straight into res.
	vec_znx_idft(spq(module), (VEC_ZNX_BIG*)res->ptr, 1, (const VEC_ZNX_DFT*)a, 1, tmp);
	pvdai_mem_zero_secure(tmp, vec_znx_idft_tmp_bytes(spq(module)));
	pvdai_scratch_release(scratch, tmp, mark);
	return 0;
}

// FFT64: a univariate DFT polynomial has the same layout as a bivariate DFT polynomial with one limb.
static PvdaBivDft* spqlios_znx_dft_view(const PvdaBackend* module, PvdaZnxDft* a)
{
	(void)module;
	return (PvdaBivDft*)a;
}

static const PvdaBivDft* spqlios_znx_dft_view_const(const PvdaBackend* module, const PvdaZnxDft* a)
{
	(void)module;
	return (const PvdaBivDft*)a;
}

// =============================================
// |                                           |
// |                PvdaZnxPrep                |
// |                                           |
// =============================================

static PvdaZnxPrep* spqlios_znx_prep_new(const PvdaBackend* module) { return new_polys(module, 1); }

static void spqlios_znx_prep_free(const PvdaBackend* module, PvdaZnxPrep* a)
{
	(void)module;
	pvdai_mem_free_aligned(a);
}

// FFT64: a prepared polynomial is nn doubles
static void spqlios_znx_prep_zero_secure(const PvdaBackend* module, PvdaZnxPrep* a)
{
	pvdai_mem_zero_secure(a, module->nn * sizeof(double));
}

// spqlios implements the products with a prepared vector only for N >= 8
#define REQUIRE_PVEC_NN(module, op)                                                                       \
	do                                                                                                    \
	{                                                                                                     \
		if ((module)->nn < 8) return pvdai_log_print_error(PVDA_STATUS_BACKEND, op ": requires nn >= 8"); \
	} while (0)

static int spqlios_znx_coef_to_prep(const PvdaBackend* module, PvdaZnxPrep* res, const PvdaZnx* a)
{
	svp_prepare(spq(module), (SVP_PPOL*)res, a->ptr);
	return 0;
}

// =============================================
// |                                           |
// |                PvdaBivDft                 |
// |                                           |
// =============================================

static PvdaBivDft* spqlios_biv_dft_new(const PvdaBackend* module, uint64_t size) { return new_polys(module, size); }

static void spqlios_biv_dft_free(const PvdaBackend* module, PvdaBivDft* a)
{
	(void)module;
	pvdai_mem_free_aligned(a);
}

static void spqlios_biv_dft_zero_secure(const PvdaBackend* module, PvdaBivDft* a, uint64_t size)
{
	pvdai_mem_zero_secure(a, size * module->nn * sizeof(double));
}

static int spqlios_biv_coef_to_dft(const PvdaBackend* module, PvdaBivDft* res, uint64_t res_size, const PvdaBivView* a)
{
	vec_znx_dft(spq(module), (VEC_ZNX_DFT*)res, res_size, a->ptr, a->nb_limbs, (uint64_t)a->stride);
	return 0;
}

static size_t spqlios_biv_dft_to_coef_scratch_bytes(const PvdaBackend* module)
{
	return pvdai_scratch_bytes(vec_znx_idft_tmp_bytes(spq(module)));
}

static int spqlios_biv_dft_to_coef(const PvdaBackend* module, const PvdaBivView* res, const PvdaBivDft* a,
                                   uint64_t a_size, PvdaScratch* scratch)
{
	// FFT64: VEC_ZNX_BIG is nn contiguous int64 per polynomial, so idft can only write into a contiguous output.
	if (res->stride != (int64_t)res->nn)
		return pvdai_log_print_error(PVDA_STATUS_INVALID_ARGUMENT,
		                             "spqlios adapter: idft output must be contiguous (stride == nn)");

	size_t mark;
	uint8_t* tmp;
	TAKE_TMP(tmp, vec_znx_idft_tmp_bytes(spq(module)), scratch, mark);
	vec_znx_idft(spq(module), (VEC_ZNX_BIG*)res->ptr, res->nb_limbs, (const VEC_ZNX_DFT*)a, a_size, tmp);
	pvdai_mem_zero_secure(tmp, vec_znx_idft_tmp_bytes(spq(module)));
	pvdai_scratch_release(scratch, tmp, mark);
	return 0;
}

static PvdaBivDft* spqlios_biv_dft_view(const PvdaBackend* module, PvdaBivDft* a, uint64_t offset)
{
	return (PvdaBivDft*)((double*)a + offset * module->nn);
}

static const PvdaBivDft* spqlios_biv_dft_view_const(const PvdaBackend* module, const PvdaBivDft* a, uint64_t offset)
{
	return (const PvdaBivDft*)((const double*)a + offset * module->nn);
}

// spqlios declares vec_dft_add but does not implement it. The DFT is linear and each DFT polynomial is nn doubles,
// so the addition is coefficient-wise.
static int spqlios_biv_dft_add(const PvdaBackend* module, PvdaBivDft* res, uint64_t res_size, const PvdaBivDft* a,
                               uint64_t a_size, const PvdaBivDft* b, uint64_t b_size)
{
	uint64_t nn = module->nn;

	double* r       = (double*)res;
	const double* x = (const double*)a;
	const double* y = (const double*)b;

	// Make x the shortest input
	if (a_size > b_size)
	{
		const double* tmp = x;
		x                 = y;
		y                 = tmp;
		uint64_t tmp_n    = a_size;
		a_size            = b_size;
		b_size            = tmp_n;
	}

	uint64_t sum_n  = res_size < a_size ? res_size : a_size;
	uint64_t copy_n = res_size < b_size ? res_size : b_size;

	for (uint64_t i = 0; i < sum_n * nn; ++i) r[i] = x[i] + y[i];
	if (copy_n > sum_n) memmove(r + sum_n * nn, y + sum_n * nn, (copy_n - sum_n) * nn * sizeof(double));
	if (res_size > copy_n) memset(r + copy_n * nn, 0, (res_size - copy_n) * nn * sizeof(double));

	return 0;
}

// =============================================
// |                                           |
// |          Scalar-vector products           |
// |                                           |
// =============================================

static int spqlios_biv_svp(const PvdaBackend* module, PvdaBivDft* res, uint64_t res_size, const PvdaZnxPrep* ppol,
                           const PvdaBivView* a)
{
	svp_apply_dft(spq(module), (const VEC_ZNX_DFT*)res, res_size, (const SVP_PPOL*)ppol, a->ptr, a->nb_limbs,
	              (uint64_t)a->stride);
	return 0;
}

static int spqlios_biv_dft_svp(const PvdaBackend* module, PvdaBivDft* res, uint64_t res_size, const PvdaZnxPrep* ppol,
                               const PvdaBivDft* a, uint64_t a_size)
{
	svp_apply_dft_to_dft(spq(module), (const VEC_ZNX_DFT*)res, res_size, (const SVP_PPOL*)ppol, (const VEC_ZNX_DFT*)a,
	                     a_size);
	return 0;
}

// =============================================
// |                                           |
// |                PvdaBivPrep                |
// |                                           |
// =============================================

static PvdaBivPrep* spqlios_biv_prep_new(const PvdaBackend* module, uint64_t size)
{
	void* res = new_polys(module, size);
	if (res) memset(res, 0, size * module->nn * sizeof(double));
	return res;
}

static void spqlios_biv_prep_free(const PvdaBackend* module, PvdaBivPrep* a)
{
	(void)module;
	pvdai_mem_free_aligned(a);
}

static size_t spqlios_biv_coef_to_prep_scratch_bytes(const PvdaBackend* module, uint64_t res_size, uint64_t a_size)
{
	return pvdai_scratch_bytes(vmp_prepare_vector_tmp_bytes(spq(module), res_size, a_size));
}

static int spqlios_biv_coef_to_prep(const PvdaBackend* module, PvdaBivPrep* res, uint64_t res_size,
                                    const PvdaBivView* a, PvdaScratch* scratch)
{
	REQUIRE_PVEC_NN(module, "pvdai_biv_coef_to_prep");
	size_t mark;
	uint8_t* tmp;
	TAKE_TMP(tmp, vmp_prepare_vector_tmp_bytes(spq(module), res_size, a->nb_limbs), scratch, mark);
	vmp_prepare_vector(spq(module), (VMP_PVEC*)res, res_size, a->ptr, a->nb_limbs, (uint64_t)a->stride, tmp);
	pvdai_scratch_release(scratch, tmp, mark);
	return 0;
}

// =============================================
// |                                           |
// |                PvdaMatPrep                |
// |                                           |
// =============================================

static PvdaMatPrep* spqlios_mat_prep_new(const PvdaBackend* module, uint64_t nrows, uint64_t ncols)
{
	// A product out of range is reported by new_polys
	return new_polys(module, ncols > 0 && nrows > UINT64_MAX / ncols ? UINT64_MAX : nrows * ncols);
}

static void spqlios_mat_prep_free(const PvdaBackend* module, PvdaMatPrep* a)
{
	(void)module;
	pvdai_mem_free_aligned(a);
}

static size_t spqlios_mat_coef_to_prep_scratch_bytes(const PvdaBackend* module, uint64_t nrows, uint64_t ncols)
{
	return pvdai_scratch_bytes(vmp_prepare_contiguous_tmp_bytes(spq(module), nrows, ncols));
}

static int spqlios_mat_coef_to_prep(const PvdaBackend* module, PvdaMatPrep* res, const PvdaBivView* a, uint64_t nrows,
                                    uint64_t ncols, PvdaScratch* scratch)
{
	// spqlios only prepares contiguous row-major matrices.
	if (a->stride != (int64_t)a->nn)
		return pvdai_log_print_error(PVDA_STATUS_INVALID_ARGUMENT,
		                             "spqlios adapter: the matrix to prepare must be contiguous (stride == nn)");

	size_t mark;
	uint8_t* tmp;
	TAKE_TMP(tmp, vmp_prepare_contiguous_tmp_bytes(spq(module), nrows, ncols), scratch, mark);
	vmp_prepare_contiguous(spq(module), (VMP_PMAT*)res, a->ptr, nrows, ncols, tmp);
	pvdai_scratch_release(scratch, tmp, mark);
	return 0;
}

// =============================================
// |                                           |
// |          Vector-matrix products           |
// |                                           |
// =============================================

static size_t spqlios_biv_vmp_scratch_bytes(const PvdaBackend* module, uint64_t res_size, uint64_t a_size,
                                            uint64_t nrows, uint64_t ncols)
{
	return pvdai_scratch_bytes(vmp_apply_dft_tmp_bytes(spq(module), res_size, a_size, nrows, ncols));
}

static int spqlios_biv_vmp(const PvdaBackend* module, PvdaBivDft* res, uint64_t res_size, const PvdaBivView* a,
                           const PvdaMatPrep* pmat, uint64_t nrows, uint64_t ncols, PvdaScratch* scratch)
{
	size_t mark;
	uint8_t* tmp;
	TAKE_TMP(tmp, vmp_apply_dft_tmp_bytes(spq(module), res_size, a->nb_limbs, nrows, ncols), scratch, mark);
	vmp_apply_dft(spq(module), (VEC_ZNX_DFT*)res, res_size, a->ptr, a->nb_limbs, (uint64_t)a->stride,
	              (const VMP_PMAT*)pmat, nrows, ncols, tmp);
	pvdai_scratch_release(scratch, tmp, mark);
	return 0;
}

static size_t spqlios_biv_dft_vmp_scratch_bytes(const PvdaBackend* module, uint64_t res_size, uint64_t a_size,
                                                uint64_t nrows, uint64_t ncols)
{
	return pvdai_scratch_bytes(vmp_apply_dft_to_dft_tmp_bytes(spq(module), res_size, a_size, nrows, ncols));
}

static int spqlios_biv_dft_vmp(const PvdaBackend* module, PvdaBivDft* res, uint64_t res_size, const PvdaBivDft* a,
                               uint64_t a_size, const PvdaMatPrep* pmat, uint64_t nrows, uint64_t ncols,
                               PvdaScratch* scratch)
{
	size_t mark;
	uint8_t* tmp;
	TAKE_TMP(tmp, vmp_apply_dft_to_dft_tmp_bytes(spq(module), res_size, a_size, nrows, ncols), scratch, mark);
	vmp_apply_dft_to_dft(spq(module), (VEC_ZNX_DFT*)res, res_size, (const VEC_ZNX_DFT*)a, a_size, (const VMP_PMAT*)pmat,
	                     nrows, ncols, tmp);
	pvdai_scratch_release(scratch, tmp, mark);
	return 0;
}

static size_t spqlios_biv_prep_vmp_scratch_bytes(const PvdaBackend* module, uint64_t res_size, uint64_t a_size,
                                                 uint64_t nrows, uint64_t ncols)
{
	return pvdai_scratch_bytes(vmp_apply_pvec_to_dft_tmp_bytes(spq(module), res_size, a_size, nrows, ncols));
}

static int spqlios_biv_prep_vmp(const PvdaBackend* module, PvdaBivDft* res, uint64_t res_size, const PvdaBivPrep* a,
                                uint64_t a_size, const PvdaMatPrep* pmat, uint64_t nrows, uint64_t ncols,
                                PvdaScratch* scratch)
{
	REQUIRE_PVEC_NN(module, "pvdai_biv_prep_vmp");
	size_t mark;
	uint8_t* tmp;
	TAKE_TMP(tmp, vmp_apply_pvec_to_dft_tmp_bytes(spq(module), res_size, a_size, nrows, ncols), scratch, mark);
	vmp_apply_pvec_to_dft(spq(module), (VEC_ZNX_DFT*)res, res_size, (const VMP_PVEC*)a, a_size, (const VMP_PMAT*)pmat,
	                      nrows, ncols, tmp);
	pvdai_scratch_release(scratch, tmp, mark);
	return 0;
}

// =============================================
// |                                           |
// |          Coefficient arithmetic           |
// |                                           |
// =============================================

static size_t spqlios_biv_normalize_scratch_bytes(const PvdaBackend* module)
{
	return pvdai_scratch_bytes(vec_znx_normalize_base2k_tmp_bytes(spq(module)));
}

static int spqlios_biv_normalize(const PvdaBackend* module, uint64_t log2_base, const PvdaBivView* res,
                                 const PvdaBivView* a, PvdaScratch* scratch)
{
	size_t mark;
	uint8_t* tmp;
	TAKE_TMP(tmp, vec_znx_normalize_base2k_tmp_bytes(spq(module)), scratch, mark);
	vec_znx_normalize_base2k(spq(module), log2_base, res->ptr, res->nb_limbs, (uint64_t)res->stride, a->ptr,
	                         a->nb_limbs, (uint64_t)a->stride, tmp);
	// The carries depend on a, which is derived from the key in encryption and decryption
	pvdai_mem_zero_secure(tmp, vec_znx_normalize_base2k_tmp_bytes(spq(module)));
	pvdai_scratch_release(scratch, tmp, mark);
	return 0;
}

static size_t spqlios_znx_mul_scratch_bytes(const PvdaBackend* module)
{
	return pvdai_scratch_bytes(znx_small_single_product_tmp_bytes(spq(module)));
}

static int spqlios_znx_mul(const PvdaBackend* module, PvdaZnx* res, const PvdaZnx* a, const PvdaZnx* b,
                           PvdaScratch* scratch)
{
	size_t mark;
	uint8_t* tmp;
	TAKE_TMP(tmp, znx_small_single_product_tmp_bytes(spq(module)), scratch, mark);
	znx_small_single_product(spq(module), res->ptr, a->ptr, b->ptr, tmp);
	pvdai_scratch_release(scratch, tmp, mark);
	return 0;
}

static int spqlios_biv_neg(const PvdaBackend* module, const PvdaBivView* res, const PvdaBivView* a)
{
	vec_znx_negate(spq(module), res->ptr, res->nb_limbs, (uint64_t)res->stride, a->ptr, a->nb_limbs,
	               (uint64_t)a->stride);
	return 0;
}

static int spqlios_biv_add(const PvdaBackend* module, const PvdaBivView* res, const PvdaBivView* a,
                           const PvdaBivView* b)
{
	vec_znx_add(spq(module), res->ptr, res->nb_limbs, (uint64_t)res->stride, a->ptr, a->nb_limbs, (uint64_t)a->stride,
	            b->ptr, b->nb_limbs, (uint64_t)b->stride);
	return 0;
}

static int spqlios_biv_sub(const PvdaBackend* module, const PvdaBivView* res, const PvdaBivView* a,
                           const PvdaBivView* b)
{
	vec_znx_sub(spq(module), res->ptr, res->nb_limbs, (uint64_t)res->stride, a->ptr, a->nb_limbs, (uint64_t)a->stride,
	            b->ptr, b->nb_limbs, (uint64_t)b->stride);
	return 0;
}

static int spqlios_znx_automorphism(const PvdaBackend* module, int64_t p, PvdaZnx* res, const PvdaZnx* a)
{
	vec_znx_automorphism(spq(module), p, res->ptr, 1, 0, a->ptr, 1, 0);
	return 0;
}

static int spqlios_biv_automorphism(const PvdaBackend* module, int64_t p, const PvdaBivView* res, const PvdaBivView* a)
{
	vec_znx_automorphism(spq(module), p, res->ptr, res->nb_limbs, (uint64_t)res->stride, a->ptr, a->nb_limbs,
	                     (uint64_t)a->stride);
	return 0;
}

static int spqlios_biv_rotate(const PvdaBackend* module, int64_t p, const PvdaBivView* res, const PvdaBivView* a)
{
	vec_znx_rotate(spq(module), p, res->ptr, res->nb_limbs, (uint64_t)res->stride, a->ptr, a->nb_limbs,
	               (uint64_t)a->stride);
	return 0;
}

// =============================================
// |                                           |
// |                Constructor                |
// |                                           |
// =============================================

PvdaBackend* pvda_backend_new_spqlios(uint64_t nn)
{
	if (nn < 2 || (nn & (nn - 1)) != 0)
	{
		pvdai_log_print(PVDA_LOG_ERROR, "spqlios backend: the ring dimension must be a power of two, at least 2");
		return NULL;
	}

	PvdaBackend* module = pvdai_backend_new(nn);
	if (!module) return NULL;
	module->impl = new_module_info(nn, FFT64);
	if (!module->impl)
	{
		pvda_backend_free(module);
		return NULL;
	}

	PvdaVirtualTable* vt = &module->vt;
	vt->impl_free        = spqlios_impl_free;

	vt->biv_mem_new         = pvdai_host_biv_mem_new;
	vt->biv_mem_free        = pvdai_host_biv_mem_free;
	vt->biv_mem_zero_secure = pvdai_host_biv_mem_zero_secure;
	vt->biv_copy            = pvdai_host_biv_copy;
	vt->biv_zero            = pvdai_host_biv_zero;
	vt->biv_load            = pvdai_host_biv_load;
	vt->biv_store           = pvdai_host_biv_store;

	vt->znx_dft_new                   = spqlios_znx_dft_new;
	vt->znx_dft_free                  = spqlios_znx_dft_free;
	vt->znx_coef_to_dft               = spqlios_znx_coef_to_dft;
	vt->znx_dft_to_coef_scratch_bytes = spqlios_znx_dft_to_coef_scratch_bytes;
	vt->znx_dft_to_coef               = spqlios_znx_dft_to_coef;
	vt->znx_dft_view                  = spqlios_znx_dft_view;
	vt->znx_dft_view_const            = spqlios_znx_dft_view_const;

	vt->znx_prep_new         = spqlios_znx_prep_new;
	vt->znx_prep_free        = spqlios_znx_prep_free;
	vt->znx_prep_zero_secure = spqlios_znx_prep_zero_secure;
	vt->znx_coef_to_prep     = spqlios_znx_coef_to_prep;

	vt->biv_dft_new                   = spqlios_biv_dft_new;
	vt->biv_dft_free                  = spqlios_biv_dft_free;
	vt->biv_dft_zero_secure           = spqlios_biv_dft_zero_secure;
	vt->biv_coef_to_dft               = spqlios_biv_coef_to_dft;
	vt->biv_dft_to_coef_scratch_bytes = spqlios_biv_dft_to_coef_scratch_bytes;
	vt->biv_dft_to_coef               = spqlios_biv_dft_to_coef;
	vt->biv_dft_view                  = spqlios_biv_dft_view;
	vt->biv_dft_view_const            = spqlios_biv_dft_view_const;
	vt->biv_dft_add                   = spqlios_biv_dft_add;

	vt->biv_svp     = spqlios_biv_svp;
	vt->biv_dft_svp = spqlios_biv_dft_svp;

	vt->biv_prep_new                   = spqlios_biv_prep_new;
	vt->biv_prep_free                  = spqlios_biv_prep_free;
	vt->biv_coef_to_prep_scratch_bytes = spqlios_biv_coef_to_prep_scratch_bytes;
	vt->biv_coef_to_prep               = spqlios_biv_coef_to_prep;

	vt->mat_prep_new                   = spqlios_mat_prep_new;
	vt->mat_prep_free                  = spqlios_mat_prep_free;
	vt->mat_coef_to_prep_scratch_bytes = spqlios_mat_coef_to_prep_scratch_bytes;
	vt->mat_coef_to_prep               = spqlios_mat_coef_to_prep;

	vt->biv_vmp_scratch_bytes      = spqlios_biv_vmp_scratch_bytes;
	vt->biv_vmp                    = spqlios_biv_vmp;
	vt->biv_dft_vmp_scratch_bytes  = spqlios_biv_dft_vmp_scratch_bytes;
	vt->biv_dft_vmp                = spqlios_biv_dft_vmp;
	vt->biv_prep_vmp_scratch_bytes = spqlios_biv_prep_vmp_scratch_bytes;
	vt->biv_prep_vmp               = spqlios_biv_prep_vmp;

	vt->biv_normalize_scratch_bytes = spqlios_biv_normalize_scratch_bytes;
	vt->biv_normalize               = spqlios_biv_normalize;
	vt->znx_mul_scratch_bytes       = spqlios_znx_mul_scratch_bytes;
	vt->znx_mul                     = spqlios_znx_mul;
	vt->biv_neg                     = spqlios_biv_neg;
	vt->biv_add                     = spqlios_biv_add;
	vt->biv_sub                     = spqlios_biv_sub;
	vt->znx_automorphism            = spqlios_znx_automorphism;
	vt->biv_automorphism            = spqlios_biv_automorphism;
	vt->biv_rotate                  = spqlios_biv_rotate;

	return module;
}
