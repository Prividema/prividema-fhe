#include "pvda/ggsw/params.h"

#include "common/log_internal.h"
#include "ggsw/ggsw_internal.h"
#include "glwe/glwe_internal.h"
#include "pvda/common/status.h"

int pvdai_ggsw_params_check(const PvdaGgswParams* params)
{
	int st = pvdai_glwe_params_check(&params->in);
	if (st == PVDA_STATUS_OK) st = pvdai_glwe_params_check(&params->row);
	if (st != PVDA_STATUS_OK) return st;
	if (params->in.nn != params->row.nn)
		return pvdai_log_print_error(PVDA_STATUS_INVALID_ARGUMENT, "GGSW params: in and row differ in nn");
	if (params->in.k > params->row.k)
		return pvdai_log_print_error(PVDA_STATUS_INVALID_ARGUMENT, "GGSW params: in.k exceeds row.k");
	return PVDA_STATUS_OK;
}

int pvda_ggsw_params_init(PvdaGgswParams* res, const PvdaGlweParams* in, const PvdaGlweParams* row)
{
	PvdaGgswParams p = {.in = *in, .row = *row};
	int st           = pvdai_ggsw_params_check(&p);
	if (st == PVDA_STATUS_OK) *res = p;
	return st;
}

int pvda_ggsw_params_is_equal(const PvdaGgswParams* a, const PvdaGgswParams* b)
{
	return pvda_glwe_params_is_equal(&a->in, &b->in) && pvda_glwe_params_is_equal(&a->row, &b->row);
}

int pvdai_gadget_params_check(const PvdaGadgetParams* params)
{
	int st = pvdai_glwe_params_check(&params->row);
	if (st != PVDA_STATUS_OK) return st;
	if (params->log2_base == 0 || params->log2_base > 63)
		return pvdai_log_print_error(PVDA_STATUS_INVALID_ARGUMENT, "gadget params: log2_base must be in [1, 63]");
	if (params->nb_limbs == 0)
		return pvdai_log_print_error(PVDA_STATUS_INVALID_ARGUMENT, "gadget params: nb_limbs must be positive");
	return PVDA_STATUS_OK;
}

int pvda_gadget_params_init(PvdaGadgetParams* res, const PvdaGlweParams* row, uint64_t log2_base, uint64_t nb_limbs)
{
	PvdaGadgetParams p = {.row = *row, .log2_base = log2_base, .nb_limbs = nb_limbs};
	int st             = pvdai_gadget_params_check(&p);
	if (st == PVDA_STATUS_OK) *res = p;
	return st;
}

int pvda_gadget_params_is_equal(const PvdaGadgetParams* a, const PvdaGadgetParams* b)
{
	return pvda_glwe_params_is_equal(&a->row, &b->row) && a->log2_base == b->log2_base && a->nb_limbs == b->nb_limbs;
}
