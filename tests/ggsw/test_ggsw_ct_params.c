#include "pvda/common/status.h"
#include "pvda/ggsw/params.h"
#include "pvda/glwe/params.h"
#include "pvda_test.h"
#include "test_utils.h"

PVDA_TEST(ggsw_params, init_and_compare)
{
	PvdaGlweParams row = pvda_test_glwe_params(1024, 8, 4, 45);
	PvdaGlweParams in  = pvda_test_glwe_params(1024, 1, 4, 10);
	PvdaGgswParams a, b;
	PVDA_ASSERT(PVDA_EQ(int, pvda_ggsw_params_init(&a, &in, &row), PVDA_STATUS_OK));
	PVDA_ASSERT(PVDA_EQ(int, pvda_ggsw_params_init(&b, &in, &row), PVDA_STATUS_OK));
	PVDA_ASSERT(pvda_glwe_params_is_equal(&a.in, &in) && pvda_glwe_params_is_equal(&a.row, &row));
	PVDA_ASSERT(pvda_ggsw_params_is_equal(&a, &b));
	PVDA_ASSERT(PVDA_EQ(int, pvda_ggsw_params_init(&b, &row, &row), PVDA_STATUS_OK));
	PVDA_ASSERT(!pvda_ggsw_params_is_equal(&a, &b));
}

PVDA_TEST(ggsw_params, rejects_invalid)
{
	PvdaGlweParams row     = pvda_test_glwe_params(1024, 1, 4, 10);
	PvdaGlweParams wide_in = pvda_test_glwe_params(1024, 2, 4, 9);
	PvdaGlweParams other_n = pvda_test_glwe_params(512, 1, 4, 10);
	PvdaGgswParams a;
	PVDA_ASSERT(PVDA_EQ(int, pvda_ggsw_params_init(&a, &wide_in, &row), PVDA_STATUS_INVALID_ARGUMENT));
	PVDA_ASSERT(PVDA_EQ(int, pvda_ggsw_params_init(&a, &other_n, &row), PVDA_STATUS_INVALID_ARGUMENT));
}

PVDA_TEST(gadget_params, init_compare_and_reject)
{
	PvdaGlweParams row = pvda_test_glwe_params(1024, 8, 4, 45);
	PvdaGadgetParams a, b;
	PVDA_ASSERT(PVDA_EQ(int, pvda_gadget_params_init(&a, &row, 4, 5), PVDA_STATUS_OK));
	PVDA_ASSERT(PVDA_EQ(u64, a.log2_base, 4));
	PVDA_ASSERT(PVDA_EQ(u64, a.nb_limbs, 5));
	PVDA_ASSERT(PVDA_EQ(int, pvda_gadget_params_init(&b, &row, 4, 5), PVDA_STATUS_OK));
	PVDA_ASSERT(pvda_gadget_params_is_equal(&a, &b));
	PVDA_ASSERT(PVDA_EQ(int, pvda_gadget_params_init(&b, &row, 4, 6), PVDA_STATUS_OK));
	PVDA_ASSERT(!pvda_gadget_params_is_equal(&a, &b));
	PVDA_ASSERT(PVDA_EQ(int, pvda_gadget_params_init(&b, &row, 0, 5), PVDA_STATUS_INVALID_ARGUMENT));
	PVDA_ASSERT(PVDA_EQ(int, pvda_gadget_params_init(&b, &row, 64, 5), PVDA_STATUS_INVALID_ARGUMENT));
	PVDA_ASSERT(PVDA_EQ(int, pvda_gadget_params_init(&b, &row, 4, 0), PVDA_STATUS_INVALID_ARGUMENT));
}
