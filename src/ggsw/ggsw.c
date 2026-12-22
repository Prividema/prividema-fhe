#include "pvda/ggsw/ggsw.h"

#include <stdlib.h>

#include "adapter/backend_internal.h"
#include "common/error_internal.h"
#include "common/log_internal.h"
#include "ggsw/ggsw_internal.h"
#include "glwe/glwe_internal.h"
#include "poly/poly_internal.h"
#include "pvda/common/status.h"
#include "pvda/poly/biv.h"
#include "pvda/poly/univ.h"

PvdaGgsw* pvda_ggsw_new(const PvdaBackend* be, const PvdaGgswParams* params)
{
	if (pvdai_ggsw_params_check(params) != PVDA_STATUS_OK) return NULL;
	if (params->row.nn != pvda_backend_get_nn(be))
	{
		pvdai_log_print_error(PVDA_STATUS_SIZE_MISMATCH, "pvda_ggsw_new: params and backend ring dimensions differ");
		return NULL;
	}
	if (params->in.nb_limbs > UINT64_MAX / params->row.nb_limbs) return NULL;
	PvdaGgsw* a = malloc(sizeof(PvdaGgsw));
	if (!a) return NULL;
	*a = (PvdaGgsw){
	    .backend = be, .params = *params, .ptr = pvdai_biv_mem_new(be, params->in.nb_limbs * params->row.nb_limbs)};
	if (!a->ptr)
	{
		free(a);
		return NULL;
	}
	return a;
}

void pvda_ggsw_free(PvdaGgsw* a)
{
	if (!a) return;
	pvdai_biv_mem_free(a->backend, a->ptr);
	free(a);
}

PvdaGlweView pvda_ggsw_get_row(const PvdaGgsw* a, uint64_t j, uint64_t i)
{
	const PvdaGlweParams* in = &a->params.in;
	if (j > in->k) return (PvdaGlweView){0};
	uint64_t r = i * (in->k + 1) + j;
	if (i >= in->nb_limbs || r >= in->nb_limbs) return (PvdaGlweView){0};
	const PvdaGlweParams* row = &a->params.row;
	return (PvdaGlweView){.backend = a->backend, .params = *row, .ptr = a->ptr + r * row->nb_limbs * row->nn};
}

/** @brief All the rows of a as one bivariate of in.nb_limbs * row.nb_limbs limbs, in memory order. */
static PvdaBivView get_biv(const PvdaGgsw* a)
{
	const PvdaGlweParams* row = &a->params.row;
	return (PvdaBivView){.backend   = a->backend,
	                     .nn        = row->nn,
	                     .nb_limbs  = a->params.in.nb_limbs * row->nb_limbs,
	                     .log2_base = row->log2_base,
	                     .stride    = (int64_t)row->nn,
	                     .ptr       = a->ptr};
}

static int check_same(const PvdaBackend* be, const PvdaGgsw* res, const PvdaGgsw* a)
{
	int st = pvdai_glwe_check_backend(be, res->backend);
	if (st == PVDA_STATUS_OK) st = pvdai_glwe_check_backend(be, a->backend);
	if (st == PVDA_STATUS_OK && !pvda_ggsw_params_is_equal(&res->params, &a->params))
		st = pvdai_log_print_error(PVDA_STATUS_SIZE_MISMATCH, "GGSW operands have different layouts");
	return st;
}

int pvda_ggsw_encrypt(const PvdaBackend* be, PvdaRng* rng, PvdaGgsw* res, const PvdaGlweSkPrep* sk, const PvdaZnx* m,
                      const PvdaNoise* noise)
{
	PvdaStatus status         = PVDA_STATUS_OK;
	const PvdaGlweParams* in  = &res->params.in;
	const PvdaGlweParams* row = &res->params.row;
	PvdaZnxDft* m_dft         = NULL;
	PvdaZnxDft* m_s_dft       = NULL;
	PvdaZnx* m_s              = NULL;
	PvdaBiv* phase            = NULL;
	PVDA_TRY(pvdai_glwe_check_backend(be, res->backend));
	PVDA_TRY(pvdai_glwe_check_key(be, row, sk));
	if (m->nn != row->nn) PVDA_FAIL(PVDA_STATUS_SIZE_MISMATCH, "pvda_ggsw_encrypt: m and res differ in nn");
	m_dft   = pvda_znx_dft_new(be);
	m_s_dft = pvda_znx_dft_new(be);
	m_s     = pvda_znx_new(row->nn);
	phase   = pvda_biv_new(be, row->nb_limbs_mask, row->log2_base);
	PVDA_TRY_ALLOC(m_dft);
	PVDA_TRY_ALLOC(m_s_dft);
	PVDA_TRY_ALLOC(m_s);
	PVDA_TRY_ALLOC(phase);

	PVDA_TRY(pvda_znx_coef_to_dft(be, m_dft, m));
	for (uint64_t r = 0; r < in->nb_limbs; ++r)
	{
		uint64_t j = r % (in->k + 1);
		uint64_t i = r / (in->k + 1);
		if (j < in->k)
		{
			// m_s = -m * s_j
			PVDA_TRY(pvdai_biv_dft_svp(be, pvdai_znx_dft_view(be, m_s_dft), 1, pvda_glwe_sk_prep_get_poly(sk, j),
			                           pvdai_znx_dft_view_const(be, m_dft), 1));
			PVDA_TRY(pvda_znx_dft_to_coef(be, m_s, m_s_dft));
			for (uint64_t p = 0; p < row->nn; ++p) m_s->ptr[p] = -m_s->ptr[p];
		}
		PVDA_TRY(pvda_znx_to_biv(be, &phase->v, j < in->k ? m_s : m, (int64_t)(in->log2_base * (i + 1))));
		PvdaGlweView ct = pvda_ggsw_get_row(res, j, i);
		PVDA_TRY(pvda_glwe_encrypt(be, rng, &ct, sk, &phase->v, noise));
	}
cleanup:
	pvdai_biv_free_secure(phase);
	pvdai_znx_free_secure(m_s);
	pvdai_znx_dft_free_secure(be, m_s_dft);
	pvdai_znx_dft_free_secure(be, m_dft);
	return status;
}

int pvda_ggsw_add(const PvdaBackend* be, PvdaGgsw* res, const PvdaGgsw* a, const PvdaGgsw* b)
{
	PvdaStatus status = PVDA_STATUS_OK;
	PVDA_TRY(check_same(be, res, a));
	PVDA_TRY(check_same(be, res, b));
	PvdaBivView r = get_biv(res), x = get_biv(a), y = get_biv(b);
	PVDA_TRY(pvda_biv_add(be, &r, &x, &y));
cleanup:
	return status;
}

int pvda_ggsw_normalize(const PvdaBackend* be, PvdaGgsw* res, const PvdaGgsw* a)
{
	PvdaStatus status        = PVDA_STATUS_OK;
	const PvdaGlweParams* in = &res->params.in;
	PVDA_TRY(check_same(be, res, a));
	for (uint64_t r = 0; r < in->nb_limbs; ++r)
	{
		PvdaGlweView x = pvda_ggsw_get_row(res, r % (in->k + 1), r / (in->k + 1));
		PvdaGlweView y = pvda_ggsw_get_row(a, r % (in->k + 1), r / (in->k + 1));
		PVDA_TRY(pvda_glwe_normalize(be, &x, &y));
	}
cleanup:
	return status;
}

int pvda_ggsw_mul_poly(const PvdaBackend* be, PvdaGgsw* res, const PvdaGgsw* a, const PvdaZnxPrep* u)
{
	PvdaStatus status = PVDA_STATUS_OK;
	PvdaBivDft* tmp   = NULL;
	PVDA_TRY(check_same(be, res, a));
	PvdaBivView r = get_biv(res), x = get_biv(a);
	tmp = pvdai_biv_dft_new(be, x.nb_limbs);
	PVDA_TRY_ALLOC(tmp);
	PVDA_TRY(pvdai_biv_svp(be, tmp, x.nb_limbs, u, &x));
	PVDA_TRY(pvdai_biv_dft_to_coef(be, &r, tmp, x.nb_limbs, NULL));
cleanup:
	pvdai_biv_dft_free(be, tmp);
	return status;
}

PvdaGgswPrep* pvda_ggsw_prep_new(const PvdaBackend* be, const PvdaGgswParams* params)
{
	if (pvdai_ggsw_params_check(params) != PVDA_STATUS_OK) return NULL;
	if (params->row.nn != pvda_backend_get_nn(be))
	{
		pvdai_log_print_error(PVDA_STATUS_SIZE_MISMATCH,
		                      "pvda_ggsw_prep_new: params and backend ring dimensions differ");
		return NULL;
	}
	PvdaGgswPrep* a = malloc(sizeof(PvdaGgswPrep));
	if (!a) return NULL;
	*a = (PvdaGgswPrep){
	    .backend = be, .params = *params, .mat = pvdai_mat_prep_new(be, params->in.nb_limbs, params->row.nb_limbs)};
	if (!a->mat)
	{
		free(a);
		return NULL;
	}
	return a;
}

void pvda_ggsw_prep_free(PvdaGgswPrep* a)
{
	if (!a) return;
	pvdai_mat_prep_free(a->backend, a->mat);
	free(a);
}

int pvda_ggsw_prepare(const PvdaBackend* be, PvdaGgswPrep* res, const PvdaGgsw* a)
{
	PvdaStatus status = PVDA_STATUS_OK;
	PVDA_TRY(pvdai_glwe_check_backend(be, res->backend));
	PVDA_TRY(pvdai_glwe_check_backend(be, a->backend));
	if (!pvda_ggsw_params_is_equal(&res->params, &a->params))
		PVDA_FAIL(PVDA_STATUS_SIZE_MISMATCH, "pvda_ggsw_prepare: different layouts");
	PvdaBivView x = get_biv(a);
	PVDA_TRY(pvdai_mat_coef_to_prep(be, res->mat, &x, a->params.in.nb_limbs, a->params.row.nb_limbs, NULL));
cleanup:
	return status;
}

int pvda_glwe_external_product_to_dft(const PvdaBackend* be, PvdaGlweDft* res, const PvdaGlweView* a,
                                      const PvdaGgswPrep* b)
{
	PvdaStatus status = PVDA_STATUS_OK;
	PVDA_TRY(pvdai_glwe_check_backend(be, b->backend));
	PVDA_TRY(pvdai_glwe_check_backend(be, res->backend));
	PVDA_TRY(pvdai_glwe_params_check_shape(&a->params, &b->params.in));
	PVDA_TRY(pvdai_glwe_params_check_shape(&res->params, &b->params.row));
	PvdaBivView x = pvda_glwe_get_biv(a);
	PVDA_TRY(pvdai_biv_vmp(be, res->dft, res->params.nb_limbs, &x, b->mat, b->params.in.nb_limbs,
	                       b->params.row.nb_limbs, NULL));
cleanup:
	return status;
}

int pvda_glwe_external_product(const PvdaBackend* be, const PvdaGlweView* res, const PvdaGlweView* a,
                               const PvdaGgswPrep* b)
{
	PvdaStatus status = PVDA_STATUS_OK;
	PvdaGlweDft* tmp  = NULL;
	PVDA_TRY(pvdai_glwe_check_backend(be, res->backend));
	tmp = pvda_glwe_dft_new(be, &res->params);
	PVDA_TRY_ALLOC(tmp);
	PVDA_TRY(pvda_glwe_external_product_to_dft(be, tmp, a, b));
	PVDA_TRY(pvda_glwe_dft_to_coef(be, res, tmp));
cleanup:
	pvda_glwe_dft_free(tmp);
	return status;
}
