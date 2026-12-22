#include "pvda/ggsw/key.h"

#include <stdlib.h>

#include "adapter/backend_internal.h"
#include "common/compat_internal.h"
#include "common/error_internal.h"
#include "common/log_internal.h"
#include "ggsw/ggsw_internal.h"
#include "glwe/glwe_internal.h"
#include "poly/poly_internal.h"
#include "pvda/common/status.h"
#include "pvda/poly/biv.h"
#include "pvda/poly/univ.h"

// =============================================
// |                                           |
// |          Keyswitching keys                |
// |                                           |
// =============================================

PvdaKsk* pvda_ksk_new(const PvdaBackend* be, const PvdaGadgetParams* params)
{
	if (pvdai_gadget_params_check(params) != PVDA_STATUS_OK) return NULL;
	if (params->row.nn != pvda_backend_get_nn(be))
	{
		pvdai_log_print_error(PVDA_STATUS_SIZE_MISMATCH, "pvda_ksk_new: params and backend ring dimensions differ");
		return NULL;
	}
	PvdaKsk* a = calloc(1, sizeof(PvdaKsk));
	if (!a) return NULL;
	*a         = (PvdaKsk){.backend = be, .params = *params, .k = params->row.k};
	a->gadgets = calloc(a->k, sizeof(PvdaGadgetPrep*));
	int ok     = a->gadgets != NULL;
	for (uint64_t i = 0; ok && i < a->k; ++i) ok = (a->gadgets[i] = pvda_gadget_prep_new(be, params)) != NULL;
	if (ok) return a;
	pvda_ksk_free(a);
	return NULL;
}

void pvda_ksk_free(PvdaKsk* a)
{
	if (!a) return;
	if (a->gadgets)
		for (uint64_t i = 0; i < a->k; ++i) pvda_gadget_prep_free(a->gadgets[i]);
	free((void*)a->gadgets);
	free(a);
}

/** @brief res = keyswitching key encrypting the polynomials olds[i] under new_sk. */
static int ksk_encrypt(const PvdaBackend* be, PvdaRng* rng, PvdaKsk* res, const PvdaGlweSkPrep* new_sk,
                       const PvdaZnx* olds, const PvdaNoise* noise)
{
	PvdaStatus status = PVDA_STATUS_OK;
	PvdaGadget* tmp   = pvda_gadget_new(be, &res->params);
	PVDA_TRY_ALLOC(tmp);
	for (uint64_t i = 0; i < res->k; ++i)
	{
		PVDA_TRY(pvda_gadget_encrypt(be, rng, tmp, new_sk, &olds[i], noise));
		PVDA_TRY(pvda_gadget_prepare(be, res->gadgets[i], tmp));
	}
cleanup:
	pvda_gadget_free(tmp);
	return status;
}

int pvda_ksk_keygen(const PvdaBackend* be, PvdaRng* rng, PvdaKsk* res, const PvdaGlweSkPrep* new_sk,
                    const PvdaGlweSkPrep* old_sk, const PvdaNoise* noise)
{
	PvdaStatus status = PVDA_STATUS_OK;
	PvdaZnx* olds     = NULL;
	PVDA_TRY(pvdai_glwe_check_backend(be, res->backend));
	PVDA_TRY(pvdai_glwe_check_key(be, &res->params.row, new_sk));
	PVDA_TRY(pvdai_glwe_check_key(be, &res->params.row, old_sk));
	olds = calloc(res->k, sizeof(PvdaZnx));
	PVDA_TRY_ALLOC(olds);
	for (uint64_t i = 0; i < res->k; ++i) olds[i] = pvda_glwe_sk_prep_get_coef(old_sk, i);
	PVDA_TRY(ksk_encrypt(be, rng, res, new_sk, olds, noise));
cleanup:
	free(olds);
	return status;
}

/**
 * @brief res = sum_i a_i ⊡ ksk_i over the mask of a, polynomial i of a being replaced by a_i(X^auto_p) first
 * when auto_p is not 0.
 */
static int mask_products(const PvdaBackend* be, const PvdaGlweView* res, const PvdaGlweView* a, const PvdaKsk* ksk,
                         int64_t auto_p)
{
	PvdaStatus status = PVDA_STATUS_OK;
	PvdaGlwe* acc     = NULL;
	PvdaBiv* transf   = NULL;
	uint64_t transf_len =
	    res->params.nb_limbs_body > ksk->params.nb_limbs ? res->params.nb_limbs_body : ksk->params.nb_limbs;
	if (a->params.k != ksk->k) PVDA_FAIL(PVDA_STATUS_SIZE_MISMATCH, "GLWE and keyswitching key have different k");
	acc = pvda_glwe_new(be, &res->params);
	PVDA_TRY_ALLOC(acc);
	if (auto_p)
	{
		transf = pvda_biv_new(be, transf_len, a->params.log2_base);
		PVDA_TRY_ALLOC(transf);
	}
	for (uint64_t i = 0; i < ksk->k; ++i)
	{
		PvdaBivView a_i = pvda_glwe_get_poly(a, i);
		if (auto_p)
		{
			PVDA_TRY(pvda_biv_automorphism(be, &transf->v, &a_i, auto_p));
			a_i = transf->v;
		}
		const PvdaGlweView* out = i == 0 ? res : &acc->v;
		PVDA_TRY(pvda_biv_gadget_product(be, out, &a_i, ksk->gadgets[i]));
		if (i > 0) PVDA_TRY(pvda_glwe_add(be, res, res, &acc->v));
	}
cleanup:
	pvda_biv_free(transf);
	pvda_glwe_free(acc);
	return status;
}

int pvda_glwe_keyswitch(const PvdaBackend* be, const PvdaGlweView* res, const PvdaGlweView* a, const PvdaKsk* ksk)
{
	PvdaStatus status = PVDA_STATUS_OK;
	PvdaGlwe* tmp     = NULL;
	PVDA_TRY(pvdai_glwe_check_backend(be, ksk->backend));
	PVDA_TRY(pvdai_glwe_check_backend(be, res->backend));
	PVDA_TRY(pvdai_glwe_check_backend(be, a->backend));
	PVDA_TRY(pvdai_glwe_params_check_shape(&res->params, &a->params));
	if (res->ptr == a->ptr)
	{
		// res is written before a is fully read
		tmp = pvda_glwe_new(be, &res->params);
		PVDA_TRY_ALLOC(tmp);
		PVDA_TRY(pvda_glwe_keyswitch(be, &tmp->v, a, ksk));
		PVDA_TRY(pvda_glwe_copy(be, res, &tmp->v));
		goto cleanup;
	}
	// res = (0, b) - sum_i a_i ⊡ ksk_i
	PVDA_TRY(mask_products(be, res, a, ksk, 0));
	PVDA_TRY(pvda_glwe_neg(be, res, res));
	PvdaBivView b   = pvda_glwe_get_poly(a, a->params.k);
	PvdaBivView r_b = pvda_glwe_get_poly(res, res->params.k);
	PVDA_TRY(pvda_biv_add(be, &r_b, &r_b, &b));
cleanup:
	pvda_glwe_free(tmp);
	return status;
}

// =============================================
// |                                           |
// |          Automorphism keys                |
// |                                           |
// =============================================

PvdaAutokey* pvda_autokey_new(const PvdaBackend* be, const PvdaGadgetParams* params)
{
	PvdaAutokey* a = malloc(sizeof(PvdaAutokey));
	if (!a) return NULL;
	*a = (PvdaAutokey){.p = 0, .ksk = pvda_ksk_new(be, params)};
	if (a->ksk) return a;
	free(a);
	return NULL;
}

void pvda_autokey_free(PvdaAutokey* a)
{
	if (!a) return;
	pvda_ksk_free(a->ksk);
	free(a);
}

int pvda_autokey_keygen(const PvdaBackend* be, PvdaRng* rng, PvdaAutokey* res, const PvdaGlweSkPrep* sk, int64_t p,
                        const PvdaNoise* noise)
{
	PvdaStatus status = PVDA_STATUS_OK;
	PvdaZnx* olds     = NULL;
	uint64_t k        = res->ksk->k;
	if (!(p & 1)) PVDA_FAIL(PVDA_STATUS_INVALID_ARGUMENT, "pvda_autokey_keygen: p must be odd");
	PVDA_TRY(pvdai_glwe_check_backend(be, res->ksk->backend));
	PVDA_TRY(pvdai_glwe_check_key(be, &res->ksk->params.row, sk));
	olds = calloc(k, sizeof(PvdaZnx));
	PVDA_TRY_ALLOC(olds);
	for (uint64_t i = 0; i < k; ++i)
	{
		olds[i] = (PvdaZnx){.nn = sk->nn, .ptr = calloc(sk->nn, sizeof(int64_t))};
		PVDA_TRY_ALLOC(olds[i].ptr);
		// olds[i] = -auto_p(s_i)
		PvdaZnx s_i = pvda_glwe_sk_prep_get_coef(sk, i);
		PVDA_TRY(pvdai_znx_automorphism(be, &olds[i], &s_i, p));
		for (uint64_t c = 0; c < sk->nn; ++c) olds[i].ptr[c] = -olds[i].ptr[c];
	}
	PVDA_TRY(ksk_encrypt(be, rng, res->ksk, sk, olds, noise));
	res->p = p;
cleanup:
	if (olds)
		for (uint64_t i = 0; i < k; ++i)
		{
			if (olds[i].ptr) pvdai_mem_zero_secure(olds[i].ptr, sk->nn * sizeof(int64_t));
			free(olds[i].ptr);
		}
	free(olds);
	return status;
}

int pvda_glwe_automorphism(const PvdaBackend* be, const PvdaGlweView* res, const PvdaGlweView* a,
                           const PvdaAutokey* key)
{
	PvdaStatus status = PVDA_STATUS_OK;
	PvdaBiv* b        = NULL;
	PvdaGlwe* tmp     = NULL;
	if (key->p == 0) PVDA_FAIL(PVDA_STATUS_INVALID_ARGUMENT, "pvda_glwe_automorphism: the key is not generated");
	PVDA_TRY(pvdai_glwe_check_backend(be, key->ksk->backend));
	PVDA_TRY(pvdai_glwe_check_backend(be, res->backend));
	PVDA_TRY(pvdai_glwe_check_backend(be, a->backend));
	PVDA_TRY(pvdai_glwe_params_check_shape(&res->params, &a->params));
	if (res->ptr == a->ptr)
	{
		// res is written before a is fully read
		tmp = pvda_glwe_new(be, &res->params);
		PVDA_TRY_ALLOC(tmp);
		PVDA_TRY(pvda_glwe_automorphism(be, &tmp->v, a, key));
		PVDA_TRY(pvda_glwe_copy(be, res, &tmp->v));
		goto cleanup;
	}
	// res = (0, auto(b)) + sum_i auto(a_i) ⊡ ksk_i, ksk_i encrypting -auto(s_i)
	PVDA_TRY(mask_products(be, res, a, key->ksk, key->p));
	b = pvda_biv_new(
	    be,
	    res->params.nb_limbs_body > key->ksk->params.nb_limbs ? res->params.nb_limbs_body : key->ksk->params.nb_limbs,
	    res->params.log2_base);
	PVDA_TRY_ALLOC(b);
	PvdaBivView a_b = pvda_glwe_get_poly(a, a->params.k);
	PVDA_TRY(pvda_biv_automorphism(be, &b->v, &a_b, key->p));
	PvdaBivView r_b = pvda_glwe_get_poly(res, res->params.k);
	PVDA_TRY(pvda_biv_add(be, &r_b, &r_b, &b->v));
cleanup:
	pvda_glwe_free(tmp);
	pvda_biv_free(b);
	return status;
}

PvdaAutokeySet* pvda_autokey_set_new(uint64_t size)
{
	PvdaAutokeySet* a = malloc(sizeof(PvdaAutokeySet));
	if (!a) return NULL;
	*a = (PvdaAutokeySet){.size = size, .keys = calloc(size ? size : 1, sizeof(PvdaAutokey*))};
	if (a->keys) return a;
	free(a);
	return NULL;
}

void pvda_autokey_set_free(PvdaAutokeySet* a)
{
	if (!a) return;
	for (uint64_t i = 0; i < a->size; ++i) pvda_autokey_free(a->keys[i]);
	free((void*)a->keys);
	free(a);
}

int pvda_autokey_set_add(PvdaAutokeySet* set, PvdaAutokey* key)
{
	int inside = key->p > 0 && (uint64_t)key->p < set->size;
	// A key regenerated with another p leaves its previous index
	for (uint64_t i = 0; i < set->size; ++i)
		if (set->keys[i] == key && (!inside || i != (uint64_t)key->p)) set->keys[i] = NULL;
	if (!inside)
		return pvdai_log_print_error(PVDA_STATUS_INVALID_ARGUMENT, "pvda_autokey_set_add: p is outside the set");
	if (set->keys[key->p] != key) pvda_autokey_free(set->keys[key->p]);
	set->keys[key->p] = key;
	return PVDA_STATUS_OK;
}

const PvdaAutokey* pvda_autokey_set_get(const PvdaAutokeySet* set, int64_t p)
{
	if (p <= 0 || (uint64_t)p >= set->size || !set->keys[p] || set->keys[p]->p != p) return NULL;
	return set->keys[p];
}

// =============================================
// |                                           |
// |          GGSW keys                        |
// |                                           |
// =============================================

PvdaGgswKsk* pvda_ggsw_ksk_new(const PvdaBackend* be, const PvdaGgswParams* params)
{
	if (pvdai_ggsw_params_check(params) != PVDA_STATUS_OK) return NULL;
	if (params->row.nn != pvda_backend_get_nn(be))
	{
		pvdai_log_print_error(PVDA_STATUS_SIZE_MISMATCH,
		                      "pvda_ggsw_ksk_new: params and backend ring dimensions differ");
		return NULL;
	}
	PvdaGgswKsk* a = calloc(1, sizeof(PvdaGgswKsk));
	if (!a) return NULL;
	*a       = (PvdaGgswKsk){.backend = be, .params = *params, .k = params->in.k};
	a->ggsws = calloc(a->k ? a->k : 1, sizeof(PvdaGgswPrep*));
	int ok   = a->ggsws != NULL;
	for (uint64_t i = 0; ok && i < a->k; ++i) ok = (a->ggsws[i] = pvda_ggsw_prep_new(be, params)) != NULL;
	if (ok) return a;
	pvda_ggsw_ksk_free(a);
	return NULL;
}

void pvda_ggsw_ksk_free(PvdaGgswKsk* a)
{
	if (!a) return;
	if (a->ggsws)
		for (uint64_t i = 0; i < a->k; ++i) pvda_ggsw_prep_free(a->ggsws[i]);
	free((void*)a->ggsws);
	free(a);
}

int pvda_ggsw_ksk_keygen(const PvdaBackend* be, PvdaRng* rng, PvdaGgswKsk* res, const PvdaGlweSkPrep* sk,
                         const PvdaNoise* noise)
{
	PvdaStatus status = PVDA_STATUS_OK;
	PvdaZnx* neg_s    = NULL;
	PvdaGgsw* tmp     = NULL;
	PVDA_TRY(pvdai_glwe_check_backend(be, res->backend));
	PVDA_TRY(pvdai_glwe_check_key(be, &res->params.row, sk));
	neg_s = pvda_znx_new(sk->nn);
	tmp   = pvda_ggsw_new(be, &res->params);
	PVDA_TRY_ALLOC(neg_s);
	PVDA_TRY_ALLOC(tmp);
	for (uint64_t i = 0; i < res->k; ++i)
	{
		PvdaZnx s_i = pvda_glwe_sk_prep_get_coef(sk, i);
		for (uint64_t c = 0; c < sk->nn; ++c) neg_s->ptr[c] = -s_i.ptr[c];
		PVDA_TRY(pvda_ggsw_encrypt(be, rng, tmp, sk, neg_s, noise));
		PVDA_TRY(pvda_ggsw_prepare(be, res->ggsws[i], tmp));
	}
cleanup:
	pvdai_znx_free_secure(neg_s);
	pvda_ggsw_free(tmp);
	return status;
}
