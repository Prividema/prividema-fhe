#include <inttypes.h>
#include <math.h>
#include <stdint.h>

#include "adapter/backend_internal.h"
#include "pvda/adapter/backend.h"
#include "pvda/common/status.h"
#include "pvda/glwe/params.h"
#include "pvda/poly/biv.h"
#include "pvda/poly/sample.h"
#include "pvda_test.h"
#include "test_utils.h"

// DFT a 3-polynomial vector, take a view at each offset, iDFT the view and check it matches the input from that offset.
PVDA_TEST_P(biv_dft_at, view_matches_input_limbs, PvdaTstParams, default_params_fn)
{
	INIT_PVDA_PARAMS_GLWE(param);

	const uint64_t nn   = params_glwe->nn;
	const uint64_t size = 3;

	PvdaBiv* vec        = pvda_biv_new(module, size, 1);
	PvdaBiv* res        = pvda_biv_new(module, size, 1);
	PvdaBivDft* vec_dft = pvdai_biv_dft_new(module, size);
	PVDA_ASSERT(vec != NULL && res != NULL && vec_dft != NULL);

	// Small values so the FFT64 round trip is exact
	PVDA_ASSERT(pvda_biv_sample_uniform_pow2(module, pvda_test_rng(), &vec->v, 11) == 0);
	const int64_t* in = pvda_test_biv_coefs(&vec->v);
	PVDA_ASSERT(pvdai_biv_coef_to_dft(module, vec_dft, &vec->v, size) == 0);

	for (uint64_t offset = 0; offset < size; ++offset)
	{
		uint64_t view_size = size - offset;

		PvdaBivDft* view             = pvdai_biv_dft_view(module, vec_dft, offset);
		const PvdaBivDft* view_const = pvdai_biv_dft_view_const(module, vec_dft, offset);
		PVDA_ASSERT_MSG(view == view_const, "const and non-const views differ at offset %" PRIu64, offset);

		PvdaBivView out_vec = res->v;
		out_vec.nb_limbs    = view_size;
		PVDA_ASSERT(pvdai_biv_dft_to_coef(module, &out_vec, view_const, view_size, NULL) == 0);
		const int64_t* out = pvda_test_biv_coefs(&out_vec);

		for (uint64_t i = 0; i < view_size * nn; ++i)
			PVDA_ASSERT_MSG(PVDA_EQ(i64, out[i], in[offset * nn + i]), "offset %" PRIu64 ", coefficient %" PRIu64,
			                offset, i);
	}

	pvdai_biv_dft_free(module, vec_dft);
	pvda_biv_free(res);
	pvda_biv_free(vec);

	DELETE_PVDA_PARAMS_GLWE;
}

PVDA_TEST(biv_dft, sizes_out_of_range_return_null)
{
	PvdaBackend* module    = pvda_test_backend_new_host(64);
	const uint64_t sizes[] = {UINT64_MAX, UINT64_MAX / 64, UINT64_C(1) << 55};
	for (int i = 0; i < 3; ++i)
	{
		PVDA_ASSERT(pvdai_biv_dft_new(module, sizes[i]) == NULL);
		PVDA_ASSERT(pvdai_biv_prep_new(module, sizes[i]) == NULL);
		PVDA_ASSERT(pvdai_mat_prep_new(module, sizes[i], 1) == NULL);
		PVDA_ASSERT(pvdai_mat_prep_new(module, 2, sizes[i]) == NULL);
	}
	PVDA_ASSERT(pvdai_mat_prep_new(module, UINT64_C(1) << 32, UINT64_C(1) << 32) == NULL);
	pvda_backend_free(module);
}

PVDA_TEST(biv_dft, prepared_vector_rejects_small_ring)
{
	PvdaBackend* module = pvda_test_backend(4);
	PvdaBiv* a          = pvda_biv_new(module, 1, 1);
	PvdaBivPrep* pvec   = pvdai_biv_prep_new(module, 1);
	PVDA_ASSERT(a != NULL && pvec != NULL);
	PVDA_ASSERT(PVDA_EQ(int, pvdai_biv_coef_to_prep(module, pvec, &a->v, 1, NULL), PVDA_STATUS_BACKEND));
	pvdai_biv_prep_free(module, pvec);
	pvda_biv_free(a);
	pvda_backend_free(module);
}

PVDA_TEST(backend, ring_dimensions)
{
	const uint64_t invalid[] = {0, 1, 3, 48};
	for (int i = 0; i < 4; ++i) PVDA_ASSERT(pvda_backend_new_spqlios(invalid[i]) == NULL);
	for (uint64_t nn = 2; nn <= 4096; nn *= 2)
	{
		PvdaBackend* module = pvda_backend_new_spqlios(nn);
		PVDA_ASSERT(module != NULL);
		PVDA_ASSERT(PVDA_EQ(u64, pvda_backend_get_nn(module), nn));
		pvda_backend_free(module);
	}
	pvda_backend_free(NULL);
}

PVDA_TEST(backend, layouts_of_the_transforms)
{
	PvdaBackend* module = pvda_test_backend(16);
	PvdaBiv* owner      = pvda_biv_new(module, 8, 1);
	PvdaMatPrep* mat    = pvdai_mat_prep_new(module, 2, 2);
	PvdaBivDft* dft     = pvdai_biv_dft_new(module, 2);
	PVDA_ASSERT(owner && mat && dft);
	PvdaBivView a = owner->v;
	a.nb_limbs    = 4;
	PVDA_ASSERT(PVDA_EQ(int, pvdai_biv_coef_to_dft(module, dft, &a, 2), PVDA_STATUS_OK));
	PVDA_ASSERT(PVDA_EQ(int, pvdai_mat_coef_to_prep(module, mat, &a, 2, 2, NULL), PVDA_STATUS_OK));
	PVDA_ASSERT(PVDA_EQ(int, pvdai_mat_coef_to_prep(module, mat, &a, 2, 1, NULL), PVDA_STATUS_SIZE_MISMATCH));

	// A polynomial of another ring
	int64_t coefs[8] = {0};
	PvdaZnx x        = {.nn = 8, .ptr = coefs};
	PvdaZnxDft* xd   = pvdai_znx_dft_new(module);
	PVDA_ASSERT(xd != NULL);
	PVDA_ASSERT(PVDA_EQ(int, pvdai_znx_coef_to_dft(module, xd, &x), PVDA_STATUS_SIZE_MISMATCH));
	pvdai_znx_dft_free(module, xd);

	// Contiguous memory only
	a.stride = 32;
	PVDA_ASSERT(PVDA_EQ(int, pvdai_mat_coef_to_prep(module, mat, &a, 2, 2, NULL), PVDA_STATUS_INVALID_ARGUMENT));
	PVDA_ASSERT(PVDA_EQ(int, pvdai_biv_dft_to_coef(module, &a, dft, 2, NULL), PVDA_STATUS_INVALID_ARGUMENT));

	pvdai_biv_dft_free(module, dft);
	pvdai_mat_prep_free(module, mat);
	pvda_biv_free(owner);
	pvda_backend_free(module);
}
