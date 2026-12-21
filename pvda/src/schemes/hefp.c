#include "hefp.h"

#include <assert.h>
#include <stdint.h>

#include "common/error_internal.h"
#include "hefp_private.h"
#include "pvda/adapter/backend.h"
#include "pvda/glwe/params.h"
#include "pvda/poly/biv.h"
#include "pvda/poly/univ.h"

int hefp_encode(const PvdaBackend* module, const PvdaGlweParams* params_glwe, const PvdaBivView* out, uint64_t n_slots,
                int64_t scale_bits, PvdaComplex* in)
{
	int status = -1;

	PvdaRnx* tmp = pvda_rnx_new(params_glwe->nn);
	CHECK_ALLOC(tmp, "Tmp vector alloc failed in HE Fixed Point encoding");
	// The encoding fills only the first 2 * n_slots coefficients, the others stay zero
	CHECK_CALL(hefp_encode_internal(module, tmp->ptr, n_slots, in, 0), "HE Fixed Point encoding failed");
	CHECK_CALL(pvda_rnx_to_biv(module, out, tmp, -scale_bits),
	           "Biv conversion + scaling in HE Fixed Point encoding failed");

	status = 0;

cleanup:
	pvda_rnx_free(tmp);
	return status;
}

int hefp_decode(const PvdaBackend* module, const PvdaGlweParams* params_glwe, PvdaComplex* out, uint64_t n_slots,
                int64_t scale_bits, const PvdaBivView* in)

{
	int status = -1;

	PvdaRnx* tmp = pvda_rnx_new(params_glwe->nn);
	CHECK_ALLOC(tmp, "Tmp vector alloc failed in HE Fixed Point decoding");
	CHECK_CALL(pvda_biv_to_rnx(module, tmp, in, -scale_bits), "Biv conversion in HE Fixed Point decoding failed");
	CHECK_CALL(hefp_decode_internal(module, out, n_slots, tmp->ptr), "HE Fixed Point decoding failed");

	status = 0;

cleanup:
	pvda_rnx_free(tmp);
	return status;
}
