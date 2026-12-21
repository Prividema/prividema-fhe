#include <stdint.h>
#include <string.h>

#include "backend.h"
#include "backend_private.h"
#include "common/log_internal.h"
#include "common/scratch_internal.h"
#include "vec_znx_arithmetic.h"

/*
 * Backend on spqlios-arithmetic, FFT64 module. The implementation state is the spqlios module.
 *
 * spqlios reads a vector of polynomials in the coefficient domain as (pointer, size, stride), with the stride in
 * elements: a PolyBiv is passed as is. In FFT64, a DFT polynomial is nn contiguous doubles, and a DFT vector has no
 * stride.
 */

static inline const MODULE* spq(const PvdaBackend* module) { return (const MODULE*)module->impl; }

static void spqlios_impl_free(void* impl) { delete_module_info((MODULE*)impl); }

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
// |              BE_PolyUnivZnxDFT            |
// |                                           |
// =============================================

static BE_PolyUnivZnxDFT* spqlios_univ_dft_new(const PvdaBackend* module)
{
	return (BE_PolyUnivZnxDFT*)new_vec_znx_dft(spq(module), 1);
}

static void spqlios_univ_dft_free(const PvdaBackend* module, BE_PolyUnivZnxDFT* a)
{
	(void)module;
	delete_vec_znx_dft((VEC_ZNX_DFT*)a);
}

static int spqlios_univ_coef_to_dft(const PvdaBackend* module, BE_PolyUnivZnxDFT* res, const PolyUnivZnx* a)
{
	vec_znx_dft(spq(module), (VEC_ZNX_DFT*)res, 1, a, 1, module->nn);
	return 0;
}

static size_t spqlios_univ_dft_to_coef_scratch_bytes(const PvdaBackend* module)
{
	return pvdai_scratch_bytes(vec_znx_idft_tmp_bytes(spq(module)));
}

static int spqlios_univ_dft_to_coef(const PvdaBackend* module, PolyUnivZnx* res, const BE_PolyUnivZnxDFT* a,
                                    PvdaScratch* scratch)
{
	size_t mark;
	uint8_t* tmp;
	TAKE_TMP(tmp, vec_znx_idft_tmp_bytes(spq(module)), scratch, mark);
	// FFT64: VEC_ZNX_BIG is nn contiguous int64 per polynomial, so idft writes straight into res.
	vec_znx_idft(spq(module), (VEC_ZNX_BIG*)res, 1, (const VEC_ZNX_DFT*)a, 1, tmp);
	pvdai_scratch_release(scratch, tmp, mark);
	return 0;
}

// FFT64: a univariate DFT polynomial has the same layout as a bivariate DFT polynomial with one limb.
static const BE_PolyBivDFT* spqlios_univ_dft_view(const PvdaBackend* module, const BE_PolyUnivZnxDFT* a)
{
	(void)module;
	return (const BE_PolyBivDFT*)a;
}

// =============================================
// |                                           |
// |             BE_PolyUnivSvpPrep            |
// |                                           |
// =============================================

static BE_PolyUnivSvpPrep* spqlios_univ_prep_new(const PvdaBackend* module)
{
	return (BE_PolyUnivSvpPrep*)new_svp_ppol(spq(module));
}

static void spqlios_univ_prep_free(const PvdaBackend* module, BE_PolyUnivSvpPrep* a)
{
	(void)module;
	delete_svp_ppol((SVP_PPOL*)a);
}

// spqlios implements the products with a prepared vector only for N >= 8
#define REQUIRE_PVEC_NN(module, op)                                                                       \
	do                                                                                                    \
	{                                                                                                     \
		if ((module)->nn < 8) return pvdai_log_print_error(PVDA_STATUS_BACKEND, op ": requires nn >= 8"); \
	} while (0)

static int spqlios_univ_coef_to_prep(const PvdaBackend* module, BE_PolyUnivSvpPrep* res, const PolyUnivZnx* a)
{
	svp_prepare(spq(module), (SVP_PPOL*)res, a);
	return 0;
}

// =============================================
// |                                           |
// |                BE_PolyBivDFT              |
// |                                           |
// =============================================

static BE_PolyBivDFT* spqlios_biv_dft_new(const PvdaBackend* module, uint64_t size)
{
	return (BE_PolyBivDFT*)new_vec_znx_dft(spq(module), size);
}

static void spqlios_biv_dft_free(const PvdaBackend* module, BE_PolyBivDFT* a)
{
	(void)module;
	delete_vec_znx_dft((VEC_ZNX_DFT*)a);
}

static int spqlios_biv_coef_to_dft(const PvdaBackend* module, BE_PolyBivDFT* res, uint64_t res_size, const PolyBiv* a)
{
	vec_znx_dft(spq(module), (VEC_ZNX_DFT*)res, res_size, a->ptr, a->nb_limbs, (uint64_t)a->stride);
	return 0;
}

static size_t spqlios_biv_dft_to_coef_scratch_bytes(const PvdaBackend* module)
{
	return pvdai_scratch_bytes(vec_znx_idft_tmp_bytes(spq(module)));
}

static int spqlios_biv_dft_to_coef(const PvdaBackend* module, PolyBiv* res, const BE_PolyBivDFT* a, uint64_t a_size,
                                   PvdaScratch* scratch)
{
	// FFT64: VEC_ZNX_BIG is nn contiguous int64 per polynomial, so idft can only write into a contiguous output.
	if (res->stride != (int64_t)res->nn)
		return pvdai_log_print_error(PVDA_STATUS_INVALID_ARGUMENT,
		                             "spqlios adapter: idft output must be contiguous (stride == nn)");

	size_t mark;
	uint8_t* tmp;
	TAKE_TMP(tmp, vec_znx_idft_tmp_bytes(spq(module)), scratch, mark);
	vec_znx_idft(spq(module), (VEC_ZNX_BIG*)res->ptr, res->nb_limbs, (const VEC_ZNX_DFT*)a, a_size, tmp);
	pvdai_scratch_release(scratch, tmp, mark);
	return 0;
}

static const BE_PolyBivDFT* spqlios_biv_dft_view(const PvdaBackend* module, const BE_PolyBivDFT* a, uint64_t offset)
{
	return (const BE_PolyBivDFT*)((const double*)a + offset * module->nn);
}

// spqlios declares vec_dft_add but does not implement it. The DFT is linear and each DFT polynomial is nn doubles,
// so the addition is coefficient-wise.
static int spqlios_biv_dft_add(const PvdaBackend* module, BE_PolyBivDFT* res, uint64_t res_size, const BE_PolyBivDFT* a,
                               uint64_t a_size, const BE_PolyBivDFT* b, uint64_t b_size)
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

static int spqlios_biv_svp(const PvdaBackend* module, BE_PolyBivDFT* res, uint64_t res_size,
                           const BE_PolyUnivSvpPrep* ppol, const PolyBiv* a)
{
	svp_apply_dft(spq(module), (const VEC_ZNX_DFT*)res, res_size, (const SVP_PPOL*)ppol, a->ptr, a->nb_limbs,
	              (uint64_t)a->stride);
	return 0;
}

static int spqlios_biv_dft_svp(const PvdaBackend* module, BE_PolyBivDFT* res, uint64_t res_size,
                               const BE_PolyUnivSvpPrep* ppol, const BE_PolyBivDFT* a, uint64_t a_size)
{
	svp_apply_dft_to_dft(spq(module), (const VEC_ZNX_DFT*)res, res_size, (const SVP_PPOL*)ppol, (const VEC_ZNX_DFT*)a,
	                     a_size);
	return 0;
}

// =============================================
// |                                           |
// |             BE_PolyBivVmpPrep             |
// |                                           |
// =============================================

static BE_PolyBivVmpPrep* spqlios_biv_prep_new(const PvdaBackend* module, uint64_t size)
{
	uint64_t bytes = module->nn * size * sizeof(double);
	void* res      = spqlios_alloc(bytes);
	if (res) memset(res, 0, bytes);
	return (BE_PolyBivVmpPrep*)res;
}

static void spqlios_biv_prep_free(const PvdaBackend* module, BE_PolyBivVmpPrep* a)
{
	(void)module;
	spqlios_free(a);
}

static size_t spqlios_biv_coef_to_prep_scratch_bytes(const PvdaBackend* module, uint64_t res_size, uint64_t a_size)
{
	return pvdai_scratch_bytes(vmp_prepare_vector_tmp_bytes(spq(module), res_size, a_size));
}

static int spqlios_biv_coef_to_prep(const PvdaBackend* module, BE_PolyBivVmpPrep* res, uint64_t res_size,
                                    const PolyBiv* a, PvdaScratch* scratch)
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
// |              BE_PolyMatVmpPrep            |
// |                                           |
// =============================================

static BE_PolyMatVmpPrep* spqlios_mat_prep_new(const PvdaBackend* module, uint64_t nrows, uint64_t ncols)
{
	return (BE_PolyMatVmpPrep*)new_vmp_pmat(spq(module), nrows, ncols);
}

static void spqlios_mat_prep_free(const PvdaBackend* module, BE_PolyMatVmpPrep* a)
{
	(void)module;
	delete_vmp_pmat((VMP_PMAT*)a);
}

static size_t spqlios_mat_coef_to_prep_scratch_bytes(const PvdaBackend* module, uint64_t nrows, uint64_t ncols)
{
	return pvdai_scratch_bytes(vmp_prepare_contiguous_tmp_bytes(spq(module), nrows, ncols));
}

static int spqlios_mat_coef_to_prep(const PvdaBackend* module, BE_PolyMatVmpPrep* res, const PolyBiv* a, uint64_t nrows,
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

static int spqlios_biv_vmp(const PvdaBackend* module, BE_PolyBivDFT* res, uint64_t res_size, const PolyBiv* a,
                           const BE_PolyMatVmpPrep* pmat, uint64_t nrows, uint64_t ncols, PvdaScratch* scratch)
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

static int spqlios_biv_dft_vmp(const PvdaBackend* module, BE_PolyBivDFT* res, uint64_t res_size, const BE_PolyBivDFT* a,
                               uint64_t a_size, const BE_PolyMatVmpPrep* pmat, uint64_t nrows, uint64_t ncols,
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

static int spqlios_biv_prep_vmp(const PvdaBackend* module, BE_PolyBivDFT* res, uint64_t res_size,
                                const BE_PolyBivVmpPrep* a, uint64_t a_size, const BE_PolyMatVmpPrep* pmat,
                                uint64_t nrows, uint64_t ncols, PvdaScratch* scratch)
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

static int spqlios_biv_normalize(const PvdaBackend* module, uint64_t log2_base, PolyBiv* res, const PolyBiv* a,
                                 PvdaScratch* scratch)
{
	size_t mark;
	uint8_t* tmp;
	TAKE_TMP(tmp, vec_znx_normalize_base2k_tmp_bytes(spq(module)), scratch, mark);
	vec_znx_normalize_base2k(spq(module), log2_base, res->ptr, res->nb_limbs, (uint64_t)res->stride, a->ptr,
	                         a->nb_limbs, (uint64_t)a->stride, tmp);
	pvdai_scratch_release(scratch, tmp, mark);
	return 0;
}

static size_t spqlios_univ_mul_scratch_bytes(const PvdaBackend* module)
{
	return pvdai_scratch_bytes(znx_small_single_product_tmp_bytes(spq(module)));
}

static int spqlios_univ_mul(const PvdaBackend* module, PolyUnivZnx* res, const PolyUnivZnx* a, const PolyUnivZnx* b,
                            PvdaScratch* scratch)
{
	size_t mark;
	uint8_t* tmp;
	TAKE_TMP(tmp, znx_small_single_product_tmp_bytes(spq(module)), scratch, mark);
	znx_small_single_product(spq(module), res, a, b, tmp);
	pvdai_scratch_release(scratch, tmp, mark);
	return 0;
}

static int spqlios_biv_neg(const PvdaBackend* module, PolyBiv* res, const PolyBiv* a)
{
	vec_znx_negate(spq(module), res->ptr, res->nb_limbs, (uint64_t)res->stride, a->ptr, a->nb_limbs,
	               (uint64_t)a->stride);
	return 0;
}

static int spqlios_biv_add(const PvdaBackend* module, PolyBiv* res, const PolyBiv* a, const PolyBiv* b)
{
	vec_znx_add(spq(module), res->ptr, res->nb_limbs, (uint64_t)res->stride, a->ptr, a->nb_limbs, (uint64_t)a->stride,
	            b->ptr, b->nb_limbs, (uint64_t)b->stride);
	return 0;
}

static int spqlios_biv_sub(const PvdaBackend* module, PolyBiv* res, const PolyBiv* a, const PolyBiv* b)
{
	vec_znx_sub(spq(module), res->ptr, res->nb_limbs, (uint64_t)res->stride, a->ptr, a->nb_limbs, (uint64_t)a->stride,
	            b->ptr, b->nb_limbs, (uint64_t)b->stride);
	return 0;
}

static int spqlios_univ_automorphism(const PvdaBackend* module, int64_t p, PolyUnivZnx* res, const PolyUnivZnx* a)
{
	vec_znx_automorphism(spq(module), p, res, 1, 0, a, 1, 0);
	return 0;
}

static int spqlios_biv_automorphism(const PvdaBackend* module, int64_t p, PolyBiv* res, const PolyBiv* a)
{
	vec_znx_automorphism(spq(module), p, res->ptr, res->nb_limbs, (uint64_t)res->stride, a->ptr, a->nb_limbs,
	                     (uint64_t)a->stride);
	return 0;
}

static int spqlios_biv_rotate(const PvdaBackend* module, int64_t p, PolyBiv* res, const PolyBiv* a)
{
	vec_znx_rotate(spq(module), p, res->ptr, res->nb_limbs, (uint64_t)res->stride, a->ptr, a->nb_limbs,
	               (uint64_t)a->stride);
	return 0;
}

// =============================================
// |                                           |
// |              Constructor                  |
// |                                           |
// =============================================

PvdaBackend* pvda_new_spqlios_backend(int nn)
{
	if (nn < 2 || (nn & (nn - 1)) != 0)
	{
		pvdai_log_print(PVDA_LOG_ERROR, "spqlios backend: the ring dimension must be a power of two, at least 2");
		return NULL;
	}

	PvdaBackend* module = pvdai_backend_new((uint64_t)nn);
	if (!module) return NULL;
	module->impl = new_module_info((uint64_t)nn, FFT64);
	if (!module->impl)
	{
		pvda_delete_backend(module);
		return NULL;
	}

	PvdaVirtualTable* vt = &module->vt;
	vt->impl_free        = spqlios_impl_free;

	vt->univ_dft_new                   = spqlios_univ_dft_new;
	vt->univ_dft_free                  = spqlios_univ_dft_free;
	vt->univ_coef_to_dft               = spqlios_univ_coef_to_dft;
	vt->univ_dft_to_coef_scratch_bytes = spqlios_univ_dft_to_coef_scratch_bytes;
	vt->univ_dft_to_coef               = spqlios_univ_dft_to_coef;
	vt->univ_dft_view                  = spqlios_univ_dft_view;

	vt->univ_prep_new     = spqlios_univ_prep_new;
	vt->univ_prep_free    = spqlios_univ_prep_free;
	vt->univ_coef_to_prep = spqlios_univ_coef_to_prep;

	vt->biv_dft_new                   = spqlios_biv_dft_new;
	vt->biv_dft_free                  = spqlios_biv_dft_free;
	vt->biv_coef_to_dft               = spqlios_biv_coef_to_dft;
	vt->biv_dft_to_coef_scratch_bytes = spqlios_biv_dft_to_coef_scratch_bytes;
	vt->biv_dft_to_coef               = spqlios_biv_dft_to_coef;
	vt->biv_dft_view                  = spqlios_biv_dft_view;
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
	vt->univ_mul_scratch_bytes      = spqlios_univ_mul_scratch_bytes;
	vt->univ_mul                    = spqlios_univ_mul;
	vt->biv_neg                     = spqlios_biv_neg;
	vt->biv_add                     = spqlios_biv_add;
	vt->biv_sub                     = spqlios_biv_sub;
	vt->univ_automorphism           = spqlios_univ_automorphism;
	vt->biv_automorphism            = spqlios_biv_automorphism;
	vt->biv_rotate                  = spqlios_biv_rotate;

	return module;
}
