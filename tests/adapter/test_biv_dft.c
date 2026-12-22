#include <inttypes.h>
#include <math.h>
#include <stdint.h>
#include <stdlib.h>

#include "adapter/backend_internal.h"
#include "pvda/adapter/backend.h"
#include "pvda/common/status.h"
#include "pvda/glwe/params.h"
#include "pvda_test.h"
#include "test_utils.h"

// DFT a 3-polynomial vector, take a view at each offset, iDFT the view and check it matches the input from that offset.
PVDA_TEST_P(biv_dft_at, view_matches_input_limbs, PvdaTstParams, default_params_fn)
{
	INIT_PVDA_PARAMS_GLWE(param);

	const uint64_t nn   = params_glwe->nn;
	const uint64_t size = 3;

	int64_t* in         = malloc(size * nn * sizeof(int64_t));
	int64_t* out        = malloc(size * nn * sizeof(int64_t));
	PvdaBivDft* vec_dft = pvdai_biv_dft_new(module, size);
	PVDA_ASSERT(in != NULL && out != NULL && vec_dft != NULL);

	// Small values so the FFT64 round trip is exact
	for (uint64_t i = 0; i < size * nn; ++i) in[i] = (int64_t)(pvda_test_rand64() % 2001) - 1000;

	PvdaBivView in_vec = {
	    .backend = module, .nn = nn, .nb_limbs = size, .log2_base = 1, .stride = (int64_t)nn, .ptr = in};
	PVDA_ASSERT(pvdai_biv_coef_to_dft(module, vec_dft, &in_vec, size) == 0);

	for (uint64_t offset = 0; offset < size; ++offset)
	{
		uint64_t view_size = size - offset;

		PvdaBivDft* view             = pvdai_biv_dft_view(module, vec_dft, offset);
		const PvdaBivDft* view_const = pvdai_biv_dft_view_const(module, vec_dft, offset);
		PVDA_ASSERT_MSG(view == view_const, "const and non-const views differ at offset %" PRIu64, offset);

		PvdaBivView out_vec = {
		    .backend = module, .nn = nn, .nb_limbs = view_size, .log2_base = 1, .stride = (int64_t)nn, .ptr = out};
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
	PvdaBackend* module = pvda_test_backend(4);
	int64_t in[4]       = {1, 2, 3, 4};
	PvdaBivView a       = {.backend = module, .nn = 4, .nb_limbs = 1, .log2_base = 1, .stride = 4, .ptr = in};
	PvdaBivPrep* pvec   = pvdai_biv_prep_new(module, 1);
	PVDA_ASSERT(pvec != NULL);
	PVDA_ASSERT(PVDA_EQ(int, pvdai_biv_coef_to_prep(module, pvec, &a, 1, NULL), PVDA_STATUS_BACKEND));
	pvdai_biv_prep_free(module, pvec);
	pvda_backend_free(module);
}
