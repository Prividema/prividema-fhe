#include "pvda/ggsw/gadget.h"

#include <stdlib.h>
#include <string.h>

#include "adapter/backend_internal.h"
#include "common/error_internal.h"
#include "common/log_internal.h"
#include "common/math_internal.h"
#include "ggsw/ggsw_internal.h"
#include "glwe/glwe_internal.h"
#include "poly/poly_internal.h"
#include "pvda/common/status.h"
#include "pvda/poly/biv.h"
#include "pvda/poly/univ.h"

PvdaGadget* pvda_gadget_new(const PvdaBackend* be, const PvdaGadgetParams* params)
{
	if (pvdai_gadget_params_check(params) != PVDA_STATUS_OK) return NULL;
	if (params->row.nn != pvda_backend_get_nn(be))
	{
		pvdai_log_print_error(PVDA_STATUS_SIZE_MISMATCH, "pvda_gadget_new: params and backend ring dimensions differ");
		return NULL;
	}
	if (params->nb_limbs > UINT64_MAX / params->row.nb_limbs) return NULL;
	PvdaGadget* a = malloc(sizeof(PvdaGadget));
	if (!a) return NULL;
	*a = (PvdaGadget){
	    .backend = be, .params = *params, .ptr = pvdai_biv_mem_new(be, params->nb_limbs * params->row.nb_limbs)};
	if (!a->ptr)
	{
		free(a);
		return NULL;
	}
	return a;
}

void pvda_gadget_free(PvdaGadget* a)
{
	if (!a) return;
	pvdai_biv_mem_free(a->backend, a->ptr);
	free(a);
}

PvdaGlweView pvda_gadget_get_row(const PvdaGadget* a, uint64_t i)
{
	if (i >= a->params.nb_limbs) return (PvdaGlweView){0};
	const PvdaGlweParams* row = &a->params.row;
	return (PvdaGlweView){.backend = a->backend, .params = *row, .ptr = a->ptr + i * row->nb_limbs * row->nn};
}

/** @brief All the rows of a as one bivariate of nb_limbs * row.nb_limbs limbs, in memory order. */
static PvdaBivView get_biv(const PvdaGadget* a)
{
	const PvdaGlweParams* row = &a->params.row;
	return (PvdaBivView){.backend   = a->backend,
	                     .nn        = row->nn,
	                     .nb_limbs  = a->params.nb_limbs * row->nb_limbs,
	                     .log2_base = row->log2_base,
	                     .stride    = (int64_t)row->nn,
	                     .ptr       = a->ptr};
}

int pvda_gadget_encrypt(const PvdaBackend* be, PvdaRng* rng, PvdaGadget* res, const PvdaGlweSkPrep* sk,
                        const PvdaZnx* m, const PvdaNoise* noise)
{
	PvdaStatus status         = PVDA_STATUS_OK;
	const PvdaGlweParams* row = &res->params.row;
	PvdaBiv* phase            = NULL;
	PVDA_TRY(pvdai_glwe_check_backend(be, res->backend));
	PVDA_TRY(pvdai_glwe_check_key(be, row, sk));
	phase = pvda_biv_new(be, row->nb_limbs_mask, row->log2_base);
	PVDA_TRY_ALLOC(phase);
	for (uint64_t i = 0; i < res->params.nb_limbs; i++)
	{
		PVDA_TRY(pvda_znx_to_biv(be, &phase->v, m, (int64_t)(res->params.log2_base * (i + 1))));
		PvdaGlweView ct = pvda_gadget_get_row(res, i);
		PVDA_TRY(pvda_glwe_encrypt(be, rng, &ct, sk, &phase->v, noise));
	}
cleanup:
	pvdai_biv_free_secure(phase);
	return status;
}

int pvda_gadget_encrypt_packed(const PvdaBackend* be, PvdaRng* rng, const PvdaGlweView* res,
                               const PvdaGadgetParams* params, const PvdaGlweSkPrep* sk, const PvdaZnx* m, uint64_t d,
                               const PvdaNoise* noise)
{
	PvdaStatus status         = PVDA_STATUS_OK;
	const PvdaGlweParams* row = &res->params;
	PvdaBiv* phase            = NULL;
	PvdaBiv* tmp              = NULL;
	PvdaZnx* packed           = NULL;
	PVDA_TRY(pvdai_gadget_params_check(params));
	PVDA_TRY(pvdai_glwe_check_backend(be, res->backend));
	PVDA_TRY(pvdai_glwe_check_key(be, row, sk));
	PVDA_TRY(pvdai_glwe_params_check_shape(row, &params->row));
	if (d == 0 || d > row->nn / params->nb_limbs || d > m->nn)
		PVDA_FAIL(PVDA_STATUS_INVALID_ARGUMENT, "pvda_gadget_encrypt_packed: d * nb_limbs exceeds the ring dimension");
	phase  = pvda_biv_new(be, row->nb_limbs_mask, row->log2_base);
	tmp    = pvda_biv_new(be, row->nb_limbs_mask, row->log2_base);
	packed = pvda_znx_new(row->nn);
	PVDA_TRY_ALLOC(phase);
	PVDA_TRY_ALLOC(tmp);
	PVDA_TRY_ALLOC(packed);

	int64_t shift = (int64_t)pvdai_u64_get_log2_ceil(d * params->nb_limbs);
	for (uint64_t i = 0; i < params->nb_limbs; i++)
	{
		memset(packed->ptr, 0, packed->nn * sizeof(int64_t));
		memcpy(packed->ptr + i * d, m->ptr, d * sizeof(int64_t));
		PVDA_TRY(pvda_znx_to_biv(be, &tmp->v, packed, (int64_t)(params->log2_base * (i + 1)) + shift));
		PVDA_TRY(pvda_biv_add(be, &phase->v, &phase->v, &tmp->v));
	}
	PVDA_TRY(pvda_glwe_encrypt(be, rng, res, sk, &phase->v, noise));
cleanup:
	pvdai_znx_free_secure(packed);
	pvdai_biv_free_secure(tmp);
	pvdai_biv_free_secure(phase);
	return status;
}

PvdaGadgetPrep* pvda_gadget_prep_new(const PvdaBackend* be, const PvdaGadgetParams* params)
{
	if (pvdai_gadget_params_check(params) != PVDA_STATUS_OK) return NULL;
	if (params->row.nn != pvda_backend_get_nn(be))
	{
		pvdai_log_print_error(PVDA_STATUS_SIZE_MISMATCH,
		                      "pvda_gadget_prep_new: params and backend ring dimensions differ");
		return NULL;
	}
	PvdaGadgetPrep* a = malloc(sizeof(PvdaGadgetPrep));
	if (!a) return NULL;
	*a = (PvdaGadgetPrep){
	    .backend = be, .params = *params, .mat = pvdai_mat_prep_new(be, params->nb_limbs, params->row.nb_limbs)};
	if (!a->mat)
	{
		free(a);
		return NULL;
	}
	return a;
}

void pvda_gadget_prep_free(PvdaGadgetPrep* a)
{
	if (!a) return;
	pvdai_mat_prep_free(a->backend, a->mat);
	free(a);
}

int pvda_gadget_prepare(const PvdaBackend* be, PvdaGadgetPrep* res, const PvdaGadget* a)
{
	PvdaStatus status = PVDA_STATUS_OK;
	PVDA_TRY(pvdai_glwe_check_backend(be, res->backend));
	PVDA_TRY(pvdai_glwe_check_backend(be, a->backend));
	if (!pvda_gadget_params_is_equal(&res->params, &a->params))
		PVDA_FAIL(PVDA_STATUS_SIZE_MISMATCH, "pvda_gadget_prepare: different layouts");
	PvdaBivView x = get_biv(a);
	PVDA_TRY(pvdai_mat_coef_to_prep(be, res->mat, &x, a->params.nb_limbs, a->params.row.nb_limbs, NULL));
cleanup:
	return status;
}

static int check_product(const PvdaBackend* be, const PvdaGlweParams* res, const PvdaGadgetPrep* b)
{
	int st = pvdai_glwe_check_backend(be, b->backend);
	if (st == PVDA_STATUS_OK) st = pvdai_glwe_params_check_shape(res, &b->params.row);
	return st;
}

int pvda_biv_gadget_product(const PvdaBackend* be, const PvdaGlweView* res, const PvdaBivView* a,
                            const PvdaGadgetPrep* b)
{
	PvdaStatus status = PVDA_STATUS_OK;
	PvdaGlweDft* tmp  = NULL;
	PVDA_TRY(check_product(be, &res->params, b));
	if (a->log2_base != b->params.log2_base)
		PVDA_FAIL(PVDA_STATUS_INVALID_ARGUMENT, "pvda_biv_gadget_product: the input is not in the gadget base");
	tmp = pvda_glwe_dft_new(be, &res->params);
	PVDA_TRY_ALLOC(tmp);
	PVDA_TRY(
	    pvdai_biv_vmp(be, tmp->dft, res->params.nb_limbs, a, b->mat, b->params.nb_limbs, b->params.row.nb_limbs, NULL));
	PVDA_TRY(pvda_glwe_dft_to_coef(be, res, tmp));
cleanup:
	pvda_glwe_dft_free(tmp);
	return status;
}

int pvda_biv_dft_gadget_product(const PvdaBackend* be, PvdaGlweDft* res, const PvdaBivDft* a, const PvdaGadgetPrep* b)
{
	PvdaStatus status = PVDA_STATUS_OK;
	PVDA_TRY(pvdai_glwe_check_backend(be, res->backend));
	PVDA_TRY(check_product(be, &res->params, b));
	if (a == res->dft) PVDA_FAIL(PVDA_STATUS_INVALID_ARGUMENT, "pvda_biv_dft_gadget_product: the output is the input");
	PVDA_TRY(pvdai_biv_dft_vmp(be, res->dft, res->params.nb_limbs, a, b->params.nb_limbs, b->mat, b->params.nb_limbs,
	                           b->params.row.nb_limbs, NULL));
cleanup:
	return status;
}

int pvda_biv_prep_gadget_product(const PvdaBackend* be, PvdaGlweDft* res, const PvdaBivPrep* a, const PvdaGadgetPrep* b)
{
	PvdaStatus status = PVDA_STATUS_OK;
	PVDA_TRY(pvdai_glwe_check_backend(be, res->backend));
	PVDA_TRY(check_product(be, &res->params, b));
	PVDA_TRY(pvdai_biv_prep_vmp(be, res->dft, res->params.nb_limbs, a, b->params.nb_limbs, b->mat, b->params.nb_limbs,
	                            b->params.row.nb_limbs, NULL));
cleanup:
	return status;
}
