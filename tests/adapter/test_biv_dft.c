#include <inttypes.h>
#include <math.h>
#include <stdint.h>
#include <stdlib.h>

#include "backend.h"
#include "backend_internal.h"
#include "core/glwe/glwe_params.h"
#include "pvda/common/status.h"
#include "pvda_test.h"
#include "test_utils.h"

// DFT a 3-polynomial vector, take a view at each offset, iDFT the view and check it matches the input from that offset.
PVDA_TEST_P(biv_dft_at, view_matches_input_limbs, PvdaTstParams, default_params_fn)
{
	INIT_PVDA_PARAMS_GLWE(param);

	const uint64_t nn   = params_glwe->nn;
	const uint64_t size = 3;

	int64_t* in            = malloc(size * nn * sizeof(int64_t));
	int64_t* out           = malloc(size * nn * sizeof(int64_t));
	BE_PolyBivDFT* vec_dft = pvdai_biv_dft_new(module, size);
	PVDA_ASSERT(in != NULL && out != NULL && vec_dft != NULL);

	// Small values so the FFT64 round trip is exact
	for (uint64_t i = 0; i < size * nn; ++i) in[i] = (int64_t)(pvda_test_rand64() % 2001) - 1000;

	PolyBiv in_vec = {nn, size, (int64_t)nn, in};
	PVDA_ASSERT(pvdai_biv_coef_to_dft(module, vec_dft, size, &in_vec) == 0);

	for (uint64_t offset = 0; offset < size; ++offset)
	{
		uint64_t view_size = size - offset;

		BE_PolyBivDFT* view             = pvdai_biv_dft_view(module, vec_dft, offset);
		const BE_PolyBivDFT* view_const = pvdai_biv_dft_view_const(module, vec_dft, offset);
		PVDA_ASSERT_MSG(view == view_const, "const and non-const views differ at offset %" PRIu64, offset);

		PolyBiv out_vec = {nn, view_size, (int64_t)nn, out};
		PVDA_ASSERT(pvdai_biv_dft_to_coef(module, &out_vec, view_const, view_size, NULL) == 0);

		for (uint64_t i = 0; i < view_size * nn; ++i)
			PVDA_ASSERT_MSG(PVDA_EQ(i64, out[i], in[offset * nn + i]), "offset %" PRIu64 ", coefficient %" PRIu64,
			                offset, i);
	}

	pvdai_biv_dft_free(module, vec_dft);
	free(in);
	free(out);

	DELETE_PVDA_PARAMS_GLWE;
}

PVDA_TEST(biv_dft, prepared_vector_rejects_small_ring)
{
	PvdaBackend* module     = pvda_test_backend(4);
	int64_t in[4]           = {1, 2, 3, 4};
	PolyBiv a               = {4, 1, 4, in};
	BE_PolyBivVmpPrep* pvec = pvdai_biv_prep_new(module, 1);
	PVDA_ASSERT(pvec != NULL);
	PVDA_ASSERT(PVDA_EQ(int, pvdai_biv_coef_to_prep(module, pvec, 1, &a, NULL), PVDA_STATUS_BACKEND));
	pvdai_biv_prep_free(module, pvec);
	pvda_delete_backend(module);
}
