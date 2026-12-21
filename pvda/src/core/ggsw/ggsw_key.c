#include "ggsw_key.h"

#include <stdint.h>
#include <stdlib.h>

#include "common/error_internal.h"
#include "pvda/glwe/sk.h"
#include "pvda/poly/sample.h"
#include "pvda/poly/univ.h"

int glwegadget_to_ggsw_ksk_generate(const PvdaBackend* module, GGSWCiphertextPrep** ggsw_ksks,
                                    const GGSWParams* params_ggsw, const PvdaGlweSkPrep* sk_prep,
                                    const PvdaNoise* noise)
{
	int status  = -1;
	uint64_t nn = params_ggsw->params_glwe->nn;
	uint64_t k  = params_ggsw->params_glwe->k;

	PvdaZnx* neg_sk_i        = NULL;
	GGSWCiphertext* tmp_ggsw = NULL;
	neg_sk_i                 = pvda_znx_new(params_ggsw->params_glwe->nn);
	CHECK_ALLOC(neg_sk_i, "allocation failed in ggsw ksk generation");

	tmp_ggsw = new_ggsw(params_ggsw);
	CHECK_ALLOC(tmp_ggsw, "allocation failed in ggsw ksk generation");
	for (uint64_t i = 0; i < k; ++i)
	{
		if (!ggsw_ksks[i])
		{
			ggsw_ksks[i] = new_ggsw_prep(module, params_ggsw);
			CHECK_ALLOC(ggsw_ksks[i], "Destination GGSW allocation failed in GGSW KSK generation");
		}
		for (uint64_t p = 0; p < nn; ++p)
		{
			neg_sk_i->ptr[p] = -pvda_glwe_sk_prep_get_coef(sk_prep, i).ptr[p];
		}
		CHECK_CALL(ggsw_secret_encrypt(module, tmp_ggsw, sk_prep, neg_sk_i, noise),
		           "GGSW encryption failed in GGSW KSK generation");
		CHECK_CALL(ggsw_prepare(module, ggsw_ksks[i], tmp_ggsw), "GGSW preparation failed in GGSW KSK generation");
	}

	status = 0;
cleanup:
	delete_ggsw(tmp_ggsw);
	pvda_znx_free(neg_sk_i);
	return status;
}

//TODO: add public key crypto
