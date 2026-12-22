#include "hefp_utils.h"

#include <stdint.h>

#include "common/complex_internal.h"
#include "common/math_internal.h"

void pvda_test_hefp_slots_to_rnx(PvdaRnx* res, const PvdaComplex* slots)
{
	const uint64_t n = res->nn;
	for (uint64_t i = 0; i < n; ++i)
	{
		PvdaComplex sum = {0, 0};
		uint64_t pw     = 1;
		for (uint64_t j = 0; j < n / 2; ++j)
		{
			double theta = (double)(pw * i) * PVDA_PI / (double)n;
			sum          = pvdai_complex_add(sum, pvdai_complex_mul(pvdai_complex_get_unit(-theta), slots[j]));
			pw           = (pw * 5) & (2 * n - 1);
		}
		res->ptr[i] = 2.0 / (double)n * sum.re;
	}
}

PvdaComplex pvda_test_hefp_get_slot(const PvdaRnx* a, uint64_t j)
{
	const uint64_t n = a->nn;
	uint64_t pw      = 1;
	for (uint64_t l = 0; l < j; ++l) pw = (pw * 5) & (2 * n - 1);
	PvdaComplex root = pvdai_complex_get_unit((double)pw * PVDA_PI / (double)n);
	PvdaComplex sum  = {0, 0};
	for (uint64_t i = n; i-- > 0;)
	{
		sum = pvdai_complex_mul(sum, root);
		sum.re += a->ptr[i];
	}
	return sum;
}

void pvda_test_hefp_rnx_to_slots(PvdaComplex* slots, const PvdaRnx* a)
{
	for (uint64_t j = 0; j < a->nn / 2; ++j) slots[j] = pvda_test_hefp_get_slot(a, j);
}
