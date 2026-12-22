#include "pvda/ggsw/expand.h"

#include <stdlib.h>

#include "common/error_internal.h"
#include "common/log_internal.h"
#include "ggsw/ggsw_internal.h"
#include "glwe/glwe_internal.h"
#include "pvda/common/status.h"
#include "pvda/poly/biv.h"

static int get_key(const PvdaAutokeySet* keys, int64_t p, const PvdaAutokey** res)
{
	*res = pvda_autokey_set_get(keys, p);
	if (*res) return PVDA_STATUS_OK;
	return pvdai_log_print_error(PVDA_STATUS_INVALID_ARGUMENT, "trace: missing automorphism key");
}

/**
 * @brief One trace step on x: tmp = auto_p(x), then x' = x + tmp and, when y is set, y = (x - tmp) / X^shift, both
 * normalized.
 */
static int trace_step(const PvdaBackend* be, const PvdaGlweView* x, const PvdaGlweView* y, int64_t shift,
                      const PvdaAutokey* key, PvdaGlwe* tmp, PvdaGlwe* tmp2)
{
	PvdaStatus status = PVDA_STATUS_OK;
	PVDA_TRY(pvda_glwe_automorphism(be, &tmp->v, x, key));
	if (y)
	{
		PVDA_TRY(pvda_glwe_add(be, &tmp2->v, x, &tmp->v));
		PVDA_TRY(pvda_glwe_sub(be, &tmp->v, x, &tmp->v));
		PvdaBivView flat = pvda_glwe_get_biv(&tmp->v);
		PVDA_TRY(pvda_biv_rotate(be, &flat, &flat, -shift));
		PVDA_TRY(pvda_glwe_normalize(be, y, &tmp->v));
		PVDA_TRY(pvda_glwe_normalize(be, x, &tmp2->v));
	}
	else
	{
		PVDA_TRY(pvda_glwe_add(be, &tmp->v, x, &tmp->v));
		PVDA_TRY(pvda_glwe_normalize(be, x, &tmp->v));
	}
cleanup:
	return status;
}

int pvda_glwe_expand(const PvdaBackend* be, const PvdaGlweView* res, uint64_t n, const PvdaGlweView* a,
                     const PvdaAutokeySet* keys)
{
	PvdaStatus status = PVDA_STATUS_OK;
	PvdaGlwe* tmp     = NULL;
	PvdaGlwe* tmp2    = NULL;
	uint64_t nn       = a->params.nn;
	PVDA_TRY(pvdai_glwe_check_backend(be, a->backend));
	if (n == 0 || n > nn) PVDA_FAIL(PVDA_STATUS_INVALID_ARGUMENT, "pvda_glwe_expand: n must be in [1, N]");
	PVDA_TRY(pvda_glwe_copy(be, &res[0], a));
	if (n == 1) goto cleanup;
	tmp  = pvda_glwe_new(be, &a->params);
	tmp2 = pvda_glwe_new(be, &a->params);
	PVDA_TRY_ALLOC(tmp);
	PVDA_TRY_ALLOC(tmp2);
	// Step t splits every res[b], b < 2^t, into res[b] (even coefficients) and res[b + 2^t] (odd ones), shifted down
	for (uint64_t p = 1; p < n; p *= 2)
	{
		const PvdaAutokey* key = NULL;
		PVDA_TRY(get_key(keys, (int64_t)(nn / p + 1), &key));
		for (uint64_t b = 0; b < p; ++b)
			PVDA_TRY(trace_step(be, &res[b], b + p < n ? &res[b + p] : NULL, (int64_t)p, key, tmp, tmp2));
	}
cleanup:
	pvda_glwe_free(tmp);
	pvda_glwe_free(tmp2);
	return status;
}

int pvda_glwe_trace(const PvdaBackend* be, const PvdaGlweView* res, const PvdaGlweView* a, uint64_t n, uint64_t pos,
                    const PvdaAutokeySet* keys)
{
	PvdaStatus status = PVDA_STATUS_OK;
	PvdaGlwe* tmp     = NULL;
	uint64_t nn       = a->params.nn;
	PVDA_TRY(pvdai_glwe_check_backend(be, a->backend));
	if (n == 0 || n > nn || pos >= n)
		PVDA_FAIL(PVDA_STATUS_INVALID_ARGUMENT, "pvda_glwe_trace: needs 1 <= n <= N and pos < n");
	PVDA_TRY(pvda_glwe_copy(be, res, a));
	if (n == 1) goto cleanup;
	tmp = pvda_glwe_new(be, &a->params);
	PVDA_TRY_ALLOC(tmp);
	PvdaBivView flat = pvda_glwe_get_biv(&tmp->v);
	for (uint64_t p = 1; p < n; p *= 2, pos >>= 1)
	{
		const PvdaAutokey* key = NULL;
		PVDA_TRY(get_key(keys, (int64_t)(nn / p + 1), &key));
		PVDA_TRY(pvda_glwe_automorphism(be, &tmp->v, res, key));
		if (pos & 1)
		{
			PVDA_TRY(pvda_glwe_sub(be, &tmp->v, res, &tmp->v));
			PVDA_TRY(pvda_biv_rotate(be, &flat, &flat, -(int64_t)p));
		}
		else
			PVDA_TRY(pvda_glwe_add(be, &tmp->v, res, &tmp->v));
		PVDA_TRY(pvda_glwe_normalize(be, res, &tmp->v));
	}
cleanup:
	pvda_glwe_free(tmp);
	return status;
}

/**
 * @brief Expands a into the rows given by row(ctx, r, i) for gadget r < n and limb i < l: the packing puts limb i of
 * gadget r at coefficient i * n + r.
 */
static int expand_rows(const PvdaBackend* be, uint64_t n, uint64_t l, const PvdaGlweView* a, const PvdaAutokeySet* keys,
                       PvdaGlweView (*row)(const void* ctx, uint64_t r, uint64_t i), const void* ctx)
{
	PvdaStatus status = PVDA_STATUS_OK;
	PvdaGlweView* res = NULL;
	PVDA_TRY(pvdai_glwe_check_backend(be, a->backend));
	if (n == 0 || l == 0 || n > a->params.nn / l)
		PVDA_FAIL(PVDA_STATUS_INVALID_ARGUMENT, "expansion: n * l must be in [1, N]");
	res = calloc(n * l, sizeof(PvdaGlweView));
	PVDA_TRY_ALLOC(res);
	for (uint64_t i = 0; i < l; ++i)
		for (uint64_t r = 0; r < n; ++r)
		{
			res[i * n + r] = row(ctx, r, i);
			if (!res[i * n + r].ptr) PVDA_FAIL(PVDA_STATUS_SIZE_MISMATCH, "expansion: missing output row");
		}
	PVDA_TRY(pvda_glwe_expand(be, res, n * l, a, keys));
cleanup:
	free(res);
	return status;
}

static PvdaGlweView gadget_array_row(const void* ctx, uint64_t r, uint64_t i)
{
	PvdaGadget* const* res = ctx;
	return pvda_gadget_get_row(res[r], i);
}

int pvda_gadget_expand(const PvdaBackend* be, PvdaGadget* const* res, uint64_t n, const PvdaGlweView* a,
                       const PvdaAutokeySet* keys)
{
	PvdaStatus status = PVDA_STATUS_OK;
	if (n == 0) PVDA_FAIL(PVDA_STATUS_INVALID_ARGUMENT, "pvda_gadget_expand: n must be positive");
	for (uint64_t r = 0; r < n; ++r)
	{
		PVDA_TRY(pvdai_glwe_check_backend(be, res[r]->backend));
		if (!pvda_gadget_params_is_equal(&res[r]->params, &res[0]->params))
			PVDA_FAIL(PVDA_STATUS_SIZE_MISMATCH, "pvda_gadget_expand: outputs have different layouts");
	}
	PVDA_TRY(expand_rows(be, n, res[0]->params.nb_limbs, a, keys, gadget_array_row, res));
cleanup:
	return status;
}

typedef struct
{
	const PvdaGadget* all;
	uint64_t l;
} ConcatRows;

static PvdaGlweView gadget_concat_row(const void* ctx, uint64_t r, uint64_t i)
{
	const ConcatRows* c = ctx;
	return pvda_gadget_get_row(c->all, r * c->l + i);
}

int pvda_gadget_prep_expand(const PvdaBackend* be, PvdaGadgetPrep* res, uint64_t n, const PvdaGlweView* a,
                            const PvdaAutokeySet* keys)
{
	PvdaStatus status = PVDA_STATUS_OK;
	PvdaGadget* all   = NULL;
	if (n == 0 || res->params.nb_limbs % n != 0)
		PVDA_FAIL(PVDA_STATUS_INVALID_ARGUMENT, "pvda_gadget_prep_expand: the rows are not a multiple of n");
	PVDA_TRY(pvdai_glwe_check_backend(be, res->backend));
	all = pvda_gadget_new(be, &res->params);
	PVDA_TRY_ALLOC(all);
	ConcatRows ctx = {.all = all, .l = res->params.nb_limbs / n};
	PVDA_TRY(expand_rows(be, n, ctx.l, a, keys, gadget_concat_row, &ctx));
	PVDA_TRY(pvda_gadget_prepare(be, res, all));
cleanup:
	pvda_gadget_free(all);
	return status;
}

static PvdaGlweView ggsw_array_row(const void* ctx, uint64_t r, uint64_t i)
{
	PvdaGgsw* const* res = ctx;
	return pvda_ggsw_get_row(res[r], res[r]->params.in.k, i);
}

int pvda_ggsw_expand(const PvdaBackend* be, PvdaGgsw* const* res, uint64_t n, const PvdaGlweView* a,
                     const PvdaAutokeySet* keys, const PvdaGgswKsk* ksk)
{
	PvdaStatus status = PVDA_STATUS_OK;
	if (n == 0) PVDA_FAIL(PVDA_STATUS_INVALID_ARGUMENT, "pvda_ggsw_expand: n must be positive");
	const PvdaGlweParams* in = &res[0]->params.in;
	if (in->nb_limbs_mask != in->nb_limbs_body)
		PVDA_FAIL(PVDA_STATUS_INVALID_ARGUMENT, "pvda_ggsw_expand: the mask and body need the same limbs");
	PVDA_TRY(pvdai_glwe_params_check_shape(&ksk->params.in, &res[0]->params.row));
	PVDA_TRY(pvdai_glwe_params_check_shape(&ksk->params.row, &res[0]->params.row));
	PVDA_TRY(pvdai_glwe_check_backend(be, ksk->backend));
	for (uint64_t r = 0; r < n; ++r)
	{
		PVDA_TRY(pvdai_glwe_check_backend(be, res[r]->backend));
		if (!pvda_ggsw_params_is_equal(&res[r]->params, &res[0]->params))
			PVDA_FAIL(PVDA_STATUS_SIZE_MISMATCH, "pvda_ggsw_expand: outputs have different layouts");
	}
	uint64_t l = in->nb_limbs_body;
	// Rows of polynomial k from the packing, then rows j < k as GLWE(-s_j * m * 2^-(i+1)K) = GGSW(-s_j) ⊡ row k
	PVDA_TRY(expand_rows(be, n, l, a, keys, ggsw_array_row, res));
	for (uint64_t r = 0; r < n; ++r)
		for (uint64_t i = 0; i < l; ++i)
		{
			PvdaGlweView src = pvda_ggsw_get_row(res[r], in->k, i);
			for (uint64_t j = 0; j < in->k; ++j)
			{
				PvdaGlweView dst = pvda_ggsw_get_row(res[r], j, i);
				PVDA_TRY(pvda_glwe_external_product(be, &dst, &src, ksk->ggsws[j]));
				PVDA_TRY(pvda_glwe_normalize(be, &dst, &dst));
			}
		}
cleanup:
	return status;
}

int pvda_ggsw_prep_expand(const PvdaBackend* be, PvdaGgswPrep* const* res, uint64_t n, const PvdaGlweView* a,
                          const PvdaAutokeySet* keys, const PvdaGgswKsk* ksk)
{
	PvdaStatus status = PVDA_STATUS_OK;
	PvdaGgsw** all    = NULL;
	if (n == 0) PVDA_FAIL(PVDA_STATUS_INVALID_ARGUMENT, "pvda_ggsw_prep_expand: n must be positive");
	for (uint64_t r = 0; r < n; ++r) PVDA_TRY(pvdai_glwe_check_backend(be, res[r]->backend));
	all = calloc(n, sizeof(PvdaGgsw*));
	PVDA_TRY_ALLOC(all);
	for (uint64_t r = 0; r < n; ++r)
	{
		all[r] = pvda_ggsw_new(be, &res[r]->params);
		PVDA_TRY_ALLOC(all[r]);
	}
	PVDA_TRY(pvda_ggsw_expand(be, all, n, a, keys, ksk));
	for (uint64_t r = 0; r < n; ++r) PVDA_TRY(pvda_ggsw_prepare(be, res[r], all[r]));
cleanup:
	if (all)
		for (uint64_t r = 0; r < n; ++r) pvda_ggsw_free(all[r]);
	free((void*)all);
	return status;
}
