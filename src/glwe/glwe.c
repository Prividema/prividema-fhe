#include "pvda/glwe/glwe.h"

#include <stdlib.h>

#include "adapter/backend_internal.h"
#include "common/error_internal.h"
#include "common/log_internal.h"
#include "glwe/glwe_internal.h"
#include "poly/poly_internal.h"
#include "pvda/common/status.h"
#include "pvda/poly/biv.h"
#include "pvda/poly/sample.h"

int pvdai_glwe_params_check_shape(const PvdaGlweParams* a, const PvdaGlweParams* b)
{
	if (a->nn != b->nn || a->k != b->k)
		return pvdai_log_print_error(PVDA_STATUS_SIZE_MISMATCH, "GLWE operands have different nn or k");
	if (a->log2_base != b->log2_base)
		return pvdai_log_print_error(PVDA_STATUS_INVALID_ARGUMENT, "GLWE operands have different bases");
	return PVDA_STATUS_OK;
}

int pvdai_glwe_params_check(const PvdaGlweParams* params)
{
	PvdaGlweParams q;
	int st = pvda_glwe_params_init(&q, params->nn, params->k, params->log2_base, params->nb_limbs);
	if (st != PVDA_STATUS_OK) return st;
	if (!pvda_glwe_params_is_equal(&q, params))
		return pvdai_log_print_error(PVDA_STATUS_INVALID_ARGUMENT, "GLWE params have inconsistent limb counts");
	return PVDA_STATUS_OK;
}

PvdaGlwe* pvda_glwe_new(const PvdaBackend* be, const PvdaGlweParams* params)
{
	if (pvdai_glwe_params_check(params) != PVDA_STATUS_OK) return NULL;
	if (params->nn != pvda_backend_get_nn(be))
	{
		pvdai_log_print_error(PVDA_STATUS_SIZE_MISMATCH, "pvda_glwe_new: params and backend ring dimensions differ");
		return NULL;
	}
	PvdaGlwe* a = malloc(sizeof(PvdaGlwe));
	if (!a) return NULL;
	a->v = (PvdaGlweView){.backend = be, .params = *params, .ptr = pvdai_biv_mem_new(be, params->nb_limbs)};
	if (!a->v.ptr)
	{
		free(a);
		return NULL;
	}
	return a;
}

void pvda_glwe_free(PvdaGlwe* a)
{
	if (!a) return;
	pvdai_biv_mem_free(a->v.backend, a->v.ptr);
	free(a);
}

PvdaBivView pvda_glwe_get_poly(const PvdaGlweView* a, uint64_t j)
{
	const PvdaGlweParams* p = &a->params;
	if (j > p->k) return (PvdaBivView){0};
	return (PvdaBivView){.backend   = a->backend,
	                     .nn        = p->nn,
	                     .nb_limbs  = j == p->k ? p->nb_limbs_body : p->nb_limbs_mask,
	                     .log2_base = p->log2_base,
	                     .stride    = (int64_t)((p->k + 1) * p->nn),
	                     .ptr       = a->ptr + j * p->nn};
}

PvdaBivView pvda_glwe_get_biv(const PvdaGlweView* a)
{
	const PvdaGlweParams* p = &a->params;
	return (PvdaBivView){.backend   = a->backend,
	                     .nn        = p->nn,
	                     .nb_limbs  = p->nb_limbs,
	                     .log2_base = p->log2_base,
	                     .stride    = (int64_t)p->nn,
	                     .ptr       = a->ptr};
}

int pvda_glwe_copy(const PvdaBackend* be, const PvdaGlweView* res, const PvdaGlweView* a)
{
	PvdaStatus status = PVDA_STATUS_OK;
	PVDA_TRY(pvdai_glwe_params_check_shape(&res->params, &a->params));
	PvdaBivView r = pvda_glwe_get_biv(res), x = pvda_glwe_get_biv(a);
	PVDA_TRY(pvdai_biv_copy(be, &r, &x));
cleanup:
	return status;
}

int pvda_glwe_zero(const PvdaBackend* be, const PvdaGlweView* res)
{
	PvdaBivView r = pvda_glwe_get_biv(res);
	return pvdai_biv_zero(be, &r);
}

int pvda_glwe_add(const PvdaBackend* be, const PvdaGlweView* res, const PvdaGlweView* a, const PvdaGlweView* b)
{
	PvdaStatus status = PVDA_STATUS_OK;
	PVDA_TRY(pvdai_glwe_params_check_shape(&res->params, &a->params));
	PVDA_TRY(pvdai_glwe_params_check_shape(&res->params, &b->params));
	PvdaBivView r = pvda_glwe_get_biv(res), x = pvda_glwe_get_biv(a), y = pvda_glwe_get_biv(b);
	PVDA_TRY(pvdai_biv_add(be, &r, &x, &y));
cleanup:
	return status;
}

int pvda_glwe_sub(const PvdaBackend* be, const PvdaGlweView* res, const PvdaGlweView* a, const PvdaGlweView* b)
{
	PvdaStatus status = PVDA_STATUS_OK;
	PVDA_TRY(pvdai_glwe_params_check_shape(&res->params, &a->params));
	PVDA_TRY(pvdai_glwe_params_check_shape(&res->params, &b->params));
	PvdaBivView r = pvda_glwe_get_biv(res), x = pvda_glwe_get_biv(a), y = pvda_glwe_get_biv(b);
	PVDA_TRY(pvdai_biv_sub(be, &r, &x, &y));
cleanup:
	return status;
}

int pvda_glwe_neg(const PvdaBackend* be, const PvdaGlweView* res, const PvdaGlweView* a)
{
	PvdaStatus status = PVDA_STATUS_OK;
	PVDA_TRY(pvdai_glwe_params_check_shape(&res->params, &a->params));
	PvdaBivView r = pvda_glwe_get_biv(res), x = pvda_glwe_get_biv(a);
	PVDA_TRY(pvdai_biv_neg(be, &r, &x));
cleanup:
	return status;
}

int pvda_glwe_normalize(const PvdaBackend* be, const PvdaGlweView* res, const PvdaGlweView* a)
{
	PvdaStatus status = PVDA_STATUS_OK;
	PVDA_TRY(pvdai_glwe_params_check_shape(&res->params, &a->params));
	for (uint64_t j = 0; j <= res->params.k; j++)
	{
		PvdaBivView r = pvda_glwe_get_poly(res, j), x = pvda_glwe_get_poly(a, j);
		PVDA_TRY(pvda_biv_normalize(be, &r, &x));
	}
cleanup:
	return status;
}

int pvda_glwe_mul_poly(const PvdaBackend* be, const PvdaGlweView* res, const PvdaGlweView* a, const PvdaZnxPrep* u)
{
	PvdaStatus status = PVDA_STATUS_OK;
	PvdaBivDft* tmp   = NULL;
	PVDA_TRY(pvdai_glwe_params_check_shape(&res->params, &a->params));
	uint64_t size = a->params.nb_limbs;
	tmp           = pvdai_biv_dft_new(be, size);
	PVDA_TRY_ALLOC(tmp);
	PvdaBivView r = pvda_glwe_get_biv(res), x = pvda_glwe_get_biv(a);
	PVDA_TRY(pvdai_biv_svp(be, tmp, size, u, &x));
	PVDA_TRY(pvdai_biv_dft_to_coef(be, &r, tmp, size, NULL));
cleanup:
	pvdai_biv_dft_free(be, tmp);
	return status;
}

int pvdai_glwe_check_backend(const PvdaBackend* be, const PvdaBackend* other)
{
	if (other && pvda_backend_get_nn(other) != pvda_backend_get_nn(be))
		return pvdai_log_print_error(PVDA_STATUS_SIZE_MISMATCH, "GLWE: the operand has another ring dimension");
	if (other != be)
		return pvdai_log_print_error(PVDA_STATUS_INVALID_ARGUMENT, "GLWE: the operand belongs to another backend");
	return PVDA_STATUS_OK;
}

int pvdai_glwe_check_key(const PvdaBackend* be, const PvdaGlweParams* params, const PvdaGlweSkPrep* sk)
{
	int st = pvdai_glwe_check_backend(be, sk->backend);
	if (st != PVDA_STATUS_OK) return st;
	if (sk->nn != params->nn || sk->k != params->k)
		return pvdai_log_print_error(PVDA_STATUS_SIZE_MISMATCH, "GLWE key and ciphertext have different nn or k");
	return PVDA_STATUS_OK;
}

/** @brief res = sum_j a_j · s_j over the mask of a, with nb_limbs_mask limbs. */
static int mask_product(const PvdaBackend* be, const PvdaBivView* res, const PvdaGlweView* a, const PvdaGlweSkPrep* sk)
{
	PvdaStatus status = PVDA_STATUS_OK;
	uint64_t l_a      = a->params.nb_limbs_mask;
	PvdaBivDft* dft   = pvdai_biv_dft_new(be, l_a);
	PvdaBiv* term     = pvda_biv_new(be, l_a, a->params.log2_base);
	PVDA_TRY_ALLOC(dft);
	PVDA_TRY_ALLOC(term);
	PVDA_TRY(pvda_biv_zero(be, res));
	for (uint64_t j = 0; j < a->params.k; j++)
	{
		PvdaBivView a_j = pvda_glwe_get_poly(a, j);
		PVDA_TRY(pvdai_biv_svp(be, dft, l_a, pvda_glwe_sk_prep_get_poly(sk, j), &a_j));
		PVDA_TRY(pvda_biv_dft_to_coef(be, &term->v, dft, l_a));
		PVDA_TRY(pvda_biv_add(be, res, res, &term->v));
	}
cleanup:
	pvdai_biv_free_secure(term);
	pvdai_biv_dft_free_secure(be, dft, l_a);
	return status;
}

int pvda_glwe_encrypt(const PvdaBackend* be, PvdaRng* rng, const PvdaGlweView* res, const PvdaGlweSkPrep* sk,
                      const PvdaBivView* m, const PvdaNoise* noise)
{
	PvdaStatus status = PVDA_STATUS_OK;
	PvdaBiv* acc      = NULL;
	PvdaBiv* e        = NULL;
	PVDA_TRY(pvdai_glwe_check_key(be, &res->params, sk));
	if (m->log2_base != res->params.log2_base)
		PVDA_FAIL(PVDA_STATUS_INVALID_ARGUMENT, "pvda_glwe_encrypt: message and ciphertext have different bases");
	const PvdaGlweParams* p = &res->params;
	acc                     = pvda_biv_new(be, p->nb_limbs_mask, p->log2_base);
	e                       = pvda_biv_new(be, p->nb_limbs_mask, p->log2_base);
	PVDA_TRY_ALLOC(acc);
	PVDA_TRY_ALLOC(e);

	PVDA_TRY(pvda_biv_sample_noise(be, rng, &e->v, noise));
	for (uint64_t j = 0; j < p->k; ++j)
	{
		PvdaBivView a_j = pvda_glwe_get_poly(res, j);
		PVDA_TRY(pvda_biv_sample_uniform(be, rng, &a_j));
	}
	PVDA_TRY(mask_product(be, &acc->v, res, sk));
	PVDA_TRY(pvda_biv_add(be, &acc->v, &acc->v, &e->v));
	PVDA_TRY(pvda_biv_add(be, &acc->v, &acc->v, m));
	PvdaBivView b = pvda_glwe_get_poly(res, p->k);
	PVDA_TRY(pvda_biv_normalize(be, &b, &acc->v));
cleanup:
	pvdai_biv_free_secure(e);
	pvdai_biv_free_secure(acc);
	return status;
}

int pvda_glwe_decrypt(const PvdaBackend* be, const PvdaBivView* res, const PvdaGlweSkPrep* sk, const PvdaGlweView* a)
{
	PvdaStatus status = PVDA_STATUS_OK;
	PvdaBiv* acc      = NULL;
	PVDA_TRY(pvdai_glwe_check_key(be, &a->params, sk));
	acc = pvda_biv_new(be, a->params.nb_limbs_mask, a->params.log2_base);
	PVDA_TRY_ALLOC(acc);
	PVDA_TRY(mask_product(be, &acc->v, a, sk));
	PvdaBivView b = pvda_glwe_get_poly(a, a->params.k);
	PVDA_TRY(pvda_biv_sub(be, &acc->v, &b, &acc->v));
	PVDA_TRY(pvda_biv_normalize(be, res, &acc->v));
cleanup:
	pvdai_biv_free_secure(acc);
	return status;
}
