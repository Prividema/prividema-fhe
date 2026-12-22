#include "pvda/glwe/dft.h"

#include <stdlib.h>

#include "adapter/backend_internal.h"
#include "common/error_internal.h"
#include "common/log_internal.h"
#include "glwe/glwe_internal.h"
#include "pvda/common/status.h"

PvdaGlweDft* pvda_glwe_dft_new(const PvdaBackend* be, const PvdaGlweParams* params)
{
	if (pvdai_glwe_params_check(params) != PVDA_STATUS_OK) return NULL;
	if (params->nn != pvda_backend_get_nn(be))
	{
		pvdai_log_print_error(PVDA_STATUS_SIZE_MISMATCH,
		                      "pvda_glwe_dft_new: params and backend ring dimensions differ");
		return NULL;
	}
	PvdaGlweDft* a = malloc(sizeof(PvdaGlweDft));
	if (!a) return NULL;
	*a = (PvdaGlweDft){.backend = be, .params = *params, .dft = pvdai_biv_dft_new(be, params->nb_limbs)};
	if (!a->dft)
	{
		free(a);
		return NULL;
	}
	return a;
}

void pvda_glwe_dft_free(PvdaGlweDft* a)
{
	if (!a) return;
	pvdai_biv_dft_free(a->backend, a->dft);
	free(a);
}

int pvda_glwe_coef_to_dft(const PvdaBackend* be, PvdaGlweDft* res, const PvdaGlweView* a)
{
	PvdaStatus status = PVDA_STATUS_OK;
	PVDA_TRY(pvdai_glwe_check_backend(be, res->backend));
	PVDA_TRY(pvdai_glwe_params_check_shape(&res->params, &a->params));
	PvdaBivView x = pvda_glwe_get_biv(a);
	PVDA_TRY(pvdai_biv_coef_to_dft(be, res->dft, &x, res->params.nb_limbs));
cleanup:
	return status;
}

int pvda_glwe_dft_to_coef(const PvdaBackend* be, const PvdaGlweView* res, const PvdaGlweDft* a)
{
	PvdaStatus status = PVDA_STATUS_OK;
	PVDA_TRY(pvdai_glwe_check_backend(be, a->backend));
	PVDA_TRY(pvdai_glwe_params_check_shape(&res->params, &a->params));
	PvdaBivView r = pvda_glwe_get_biv(res);
	PVDA_TRY(pvdai_biv_dft_to_coef(be, &r, a->dft, a->params.nb_limbs, NULL));
cleanup:
	return status;
}

int pvda_glwe_dft_add(const PvdaBackend* be, PvdaGlweDft* res, const PvdaGlweDft* a, const PvdaGlweDft* b)
{
	PvdaStatus status = PVDA_STATUS_OK;
	PVDA_TRY(pvdai_glwe_check_backend(be, res->backend));
	PVDA_TRY(pvdai_glwe_check_backend(be, a->backend));
	PVDA_TRY(pvdai_glwe_check_backend(be, b->backend));
	PVDA_TRY(pvdai_glwe_params_check_shape(&res->params, &a->params));
	PVDA_TRY(pvdai_glwe_params_check_shape(&res->params, &b->params));
	PVDA_TRY(
	    pvdai_biv_dft_add(be, res->dft, res->params.nb_limbs, a->dft, a->params.nb_limbs, b->dft, b->params.nb_limbs));
cleanup:
	return status;
}

int pvda_glwe_dft_mul_poly(const PvdaBackend* be, PvdaGlweDft* res, const PvdaGlweDft* a, const PvdaZnxPrep* u)
{
	PvdaStatus status = PVDA_STATUS_OK;
	PVDA_TRY(pvdai_glwe_check_backend(be, res->backend));
	PVDA_TRY(pvdai_glwe_check_backend(be, a->backend));
	PVDA_TRY(pvdai_glwe_params_check_shape(&res->params, &a->params));
	PVDA_TRY(pvdai_biv_dft_svp(be, res->dft, res->params.nb_limbs, u, a->dft, a->params.nb_limbs));
cleanup:
	return status;
}
