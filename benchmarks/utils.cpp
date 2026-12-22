#include "utils.hpp"

#include <stdlib.h>

extern "C" {
#include "pvda/poly/biv.h"
};

PvdaGlweParams bm_glwe_params(uint64_t nn, uint64_t k, uint64_t log2_base, uint64_t nb_limbs)
{
	PvdaGlweParams res;
	if (pvda_glwe_params_init(&res, nn, k, log2_base, nb_limbs) != 0) abort();
	return res;
}

PvdaGgswParams bm_ggsw_params(const PvdaGlweParams* in, const PvdaGlweParams* row)
{
	PvdaGgswParams res;
	if (pvda_ggsw_params_init(&res, in, row) != 0) abort();
	return res;
}

PvdaGadgetParams bm_gadget_params(const PvdaGlweParams* row, uint64_t log2_base, uint64_t nb_limbs)
{
	PvdaGadgetParams res;
	if (pvda_gadget_params_init(&res, row, log2_base, nb_limbs) != 0) abort();
	return res;
}

PvdaRng* bm_rng()
{
	static PvdaRng* rng = pvda_rng_new(pvda_rng_get_default_type(), nullptr);
	if (!rng) abort();
	return rng;
}

int bm_rnx_random_vec(PvdaRnx* res, const PvdaGlweParams* params_glwe)
{
	PvdaTnx* tmp_tnx = pvda_tnx_new(params_glwe->nn);
	if (!tmp_tnx) return -1;

	int status = pvda_tnx_sample_uniform(bm_rng(), tmp_tnx);
	if (status == 0) status = pvda_tnx_to_rnx(res, tmp_tnx);

	pvda_tnx_free(tmp_tnx);
	return status;
}

int bm_glwe_encrypt_tnx(const PvdaBackend* module, const PvdaGlweView* res, const PvdaGlweSkPrep* sk, const PvdaTnx* m,
                        const PvdaNoise* noise)
{
	PvdaBiv* phase = pvda_biv_new(module, res->params.nb_limbs_mask, res->params.log2_base);
	int status     = phase ? pvda_tnx_to_biv(module, &phase->v, m, 0) : -1;
	if (status == 0) status = pvda_glwe_encrypt(module, bm_rng(), res, sk, &phase->v, noise);
	pvda_biv_free(phase);
	return status;
}

int bm_glwe_encrypt_rnx(const PvdaBackend* module, const PvdaGlweView* res, const PvdaGlweSkPrep* sk, const PvdaRnx* m,
                        const PvdaNoise* noise)
{
	PvdaBiv* phase = pvda_biv_new(module, res->params.nb_limbs_mask, res->params.log2_base);
	int status     = phase ? pvda_rnx_to_biv(module, &phase->v, m, 0) : -1;
	if (status == 0) status = pvda_glwe_encrypt(module, bm_rng(), res, sk, &phase->v, noise);
	pvda_biv_free(phase);
	return status;
}
