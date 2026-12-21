#include "pvda/glwe/params.h"

#include "common/log_internal.h"
#include "pvda/common/status.h"

int pvda_glwe_params_init(PvdaGlweParams* res, uint64_t nn, uint64_t k, uint64_t log2_base, uint64_t nb_limbs)
{
	if (nn == 0)
		return pvdai_log_print_error(PVDA_STATUS_INVALID_ARGUMENT, "pvda_glwe_params_init: nn must be positive");
	if (k == 0) return pvdai_log_print_error(PVDA_STATUS_INVALID_ARGUMENT, "pvda_glwe_params_init: k must be positive");
	if (log2_base == 0 || log2_base > 63)
		return pvdai_log_print_error(PVDA_STATUS_INVALID_ARGUMENT,
		                             "pvda_glwe_params_init: log2_base must be in [1, 63]");
	// nb_limbs = k * l_a + l_b with l_b in {l_a - 1, l_a} and l_b >= 1
	uint64_t q   = k < nb_limbs ? nb_limbs / (k + 1) : 0;
	uint64_t rem = k < nb_limbs ? nb_limbs % (k + 1) : 0;
	uint64_t l_a = rem == k ? q + 1 : q;
	if (q == 0 || (rem != 0 && rem != k))
		return pvdai_log_print_error(PVDA_STATUS_INVALID_ARGUMENT,
		                             "pvda_glwe_params_init: nb_limbs must be k * l + l with l >= 1 or k * l + l - 1 "
		                             "with l >= 2");
	*res = (PvdaGlweParams){.nn            = nn,
	                        .k             = k,
	                        .log2_base     = log2_base,
	                        .nb_limbs      = nb_limbs,
	                        .nb_limbs_mask = l_a,
	                        .nb_limbs_body = nb_limbs - k * l_a};
	return PVDA_STATUS_OK;
}

int pvda_glwe_params_is_equal(const PvdaGlweParams* a, const PvdaGlweParams* b)
{
	return a->nn == b->nn && a->k == b->k && a->log2_base == b->log2_base && a->nb_limbs == b->nb_limbs &&
	       a->nb_limbs_mask == b->nb_limbs_mask && a->nb_limbs_body == b->nb_limbs_body;
}
