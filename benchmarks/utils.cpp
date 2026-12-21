#include "utils.hpp"

#include <stdlib.h>

#include "adapter/backend_internal.h"

extern "C" {
#include "pvda/adapter/backend.h"
#include "pvda/poly/sample.h"
};

int rnx_random_vec(const PvdaBackend* module, PvdaRnx* res, GLWEParams* params_glwe)

{
	PvdaTnx* tmp_tnx = pvda_tnx_new(params_glwe->nn);
	if (!tmp_tnx) return -1;

	int status = pvda_tnx_sample_uniform(pvdai_backend_get_rng(module), tmp_tnx);
	if (status == 0) status = pvda_tnx_to_rnx(res, tmp_tnx);

	pvda_tnx_free(tmp_tnx);
	return status;
}
