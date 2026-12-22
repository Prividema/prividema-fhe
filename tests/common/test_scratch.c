#include <stdint.h>
#include <string.h>

#include "common/scratch_internal.h"
#include "pvda_test.h"

PVDA_TEST(scratch, takes_are_aligned_and_disjoint)
{
	const size_t sizes[]  = {1, 64, 65, 1000};
	size_t total          = 0;
	unsigned char* buf[4] = {NULL};
	size_t mark[4];
	for (int i = 0; i < 4; ++i) total += pvdai_scratch_bytes(sizes[i]);
	PvdaScratch* scratch = pvdai_scratch_new(total);
	PVDA_ASSERT(scratch != NULL);
	for (int round = 0; round < 2; ++round)
	{
		for (int i = 0; i < 4; ++i)
		{
			buf[i] = pvdai_scratch_take(scratch, sizes[i], &mark[i]);
			PVDA_ASSERT(buf[i] != NULL && (uintptr_t)buf[i] % 64 == 0);
			memset(buf[i], i + 1, sizes[i]);
		}
		for (int i = 0; i < 4; ++i)
			for (size_t j = 0; j < sizes[i]; ++j) PVDA_ASSERT(buf[i][j] == i + 1);

		// Full: only empty buffers fit
		size_t m;
		PVDA_ASSERT(pvdai_scratch_take(scratch, 1, &m) == NULL);
		void* empty = pvdai_scratch_take(scratch, 0, &m);
		PVDA_ASSERT(empty != NULL);
		pvdai_scratch_release(scratch, empty, m);
		for (int i = 4; i-- > 0;) pvdai_scratch_release(scratch, buf[i], mark[i]);
	}
	pvdai_scratch_free(scratch);
}

PVDA_TEST(scratch, null_scratch_allocates)
{
	size_t mark;
	unsigned char* buf = pvdai_scratch_take(NULL, 100, &mark);
	PVDA_ASSERT(buf != NULL && (uintptr_t)buf % 64 == 0);
	memset(buf, 1, 100);
	pvdai_scratch_release(NULL, buf, mark);
	pvdai_scratch_free(NULL);
	PVDA_ASSERT(pvdai_scratch_new(SIZE_MAX) == NULL);
}
