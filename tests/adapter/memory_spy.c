#include "memory_spy.h"

#include <stddef.h>
#include <string.h>

#include "adapter/backend_private.h"
#include "pvda_test.h"

#define MAX_BLOCKS 256

typedef struct
{
	const void* ptr;
	size_t bytes;
} Block;

static PvdaVirtualTable real;
static Block blocks[MAX_BLOCKS];
static PvdaTestSpyCount counts[PVDA_TEST_SPY_NB_KINDS];

static void* record(void* ptr, size_t bytes)
{
	if (!ptr) return NULL;
	for (int i = 0; i < MAX_BLOCKS; ++i)
		if (!blocks[i].ptr)
		{
			blocks[i] = (Block){.ptr = ptr, .bytes = bytes};
			return ptr;
		}
	PVDA_ASSERT_MSG(0, "memory spy: more than %d blocks", MAX_BLOCKS);
	return ptr;
}

static void check(const void* ptr, PvdaTestSpyKind kind)
{
	for (int i = 0; i < MAX_BLOCKS; ++i)
	{
		if (blocks[i].ptr != ptr) continue;
		const unsigned char* p = ptr;
		size_t n               = 0;
		while (n < blocks[i].bytes && p[n] == 0) ++n;
		if (n == blocks[i].bytes)
			counts[kind].wiped++;
		else
			counts[kind].unwiped++;
		blocks[i] = (Block){0};
		return;
	}
}

static int64_t* spy_biv_mem_new(const PvdaBackend* be, uint64_t nb_limbs)
{
	return record(real.biv_mem_new(be, nb_limbs), nb_limbs * be->nn * sizeof(int64_t));
}

static void spy_biv_mem_free(const PvdaBackend* be, int64_t* ptr)
{
	check(ptr, PVDA_TEST_SPY_BIV);
	real.biv_mem_free(be, ptr);
}

static PvdaBivDft* spy_biv_dft_new(const PvdaBackend* be, uint64_t size)
{
	return record(real.biv_dft_new(be, size), size * be->nn * sizeof(double));
}

static void spy_biv_dft_free(const PvdaBackend* be, PvdaBivDft* a)
{
	check(a, PVDA_TEST_SPY_DFT);
	real.biv_dft_free(be, a);
}

static PvdaZnxDft* spy_znx_dft_new(const PvdaBackend* be)
{
	return record(real.znx_dft_new(be), be->nn * sizeof(double));
}

static void spy_znx_dft_free(const PvdaBackend* be, PvdaZnxDft* a)
{
	check(a, PVDA_TEST_SPY_DFT);
	real.znx_dft_free(be, a);
}

static PvdaZnxPrep* spy_znx_prep_new(const PvdaBackend* be)
{
	return record(real.znx_prep_new(be), be->nn * sizeof(double));
}

static void spy_znx_prep_free(const PvdaBackend* be, PvdaZnxPrep* a)
{
	check(a, PVDA_TEST_SPY_PREP);
	real.znx_prep_free(be, a);
}

void pvda_test_spy_watch(PvdaBackend* be)
{
	PVDA_ASSERT(be->vt.biv_mem_new != spy_biv_mem_new);
	real = be->vt;
	memset(blocks, 0, sizeof(blocks));
	pvda_test_spy_reset();
	be->vt.biv_mem_new   = spy_biv_mem_new;
	be->vt.biv_mem_free  = spy_biv_mem_free;
	be->vt.biv_dft_new   = spy_biv_dft_new;
	be->vt.biv_dft_free  = spy_biv_dft_free;
	be->vt.znx_dft_new   = spy_znx_dft_new;
	be->vt.znx_dft_free  = spy_znx_dft_free;
	be->vt.znx_prep_new  = spy_znx_prep_new;
	be->vt.znx_prep_free = spy_znx_prep_free;
}

void pvda_test_spy_reset(void) { memset(counts, 0, sizeof(counts)); }

PvdaTestSpyCount pvda_test_spy_get(PvdaTestSpyKind kind) { return counts[kind]; }
