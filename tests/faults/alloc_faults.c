#include "alloc_faults.h"

#include <stddef.h>
#include <stdint.h>
#include <stdlib.h>
#if defined(_WIN32)
#include <malloc.h>
#endif

#include "adapter/backend_private.h"
#include "pvda_test.h"

static int fail_at;
static int count;
static int live;

/** @brief Counts one allocation. Returns 1 if it must fail. */
static int next_fails(void) { return ++count == fail_at; }

static void* track(void* ptr)
{
	if (ptr) live++;
	return ptr;
}

void pvda_test_alloc_fail_at(int n)
{
	fail_at = n;
	count   = 0;
}

int pvda_test_alloc_has_failed(void) { return fail_at > 0 && count >= fail_at; }

int pvda_test_alloc_get_count(void) { return count; }

int pvda_test_alloc_get_live(void) { return live; }

// =============================================
// |                                           |
// |     Host memory (see CMakeLists.txt)      |
// |                                           |
// =============================================

void* pvda_test_malloc(size_t size);
void* pvda_test_calloc(size_t n, size_t size);
void pvda_test_free(void* ptr);

void* pvda_test_malloc(size_t size) { return next_fails() ? NULL : track(malloc(size)); }

void* pvda_test_calloc(size_t n, size_t size) { return next_fails() ? NULL : track(calloc(n, size)); }

void pvda_test_free(void* ptr)
{
	if (ptr) live--;
	free(ptr);
}

#if defined(_WIN32)
void* pvda_test_aligned_malloc(size_t size, size_t alignment);
void pvda_test_aligned_free(void* ptr);

void* pvda_test_aligned_malloc(size_t size, size_t alignment)
{
	return next_fails() ? NULL : track(_aligned_malloc(size, alignment));
}

void pvda_test_aligned_free(void* ptr)
{
	if (ptr) live--;
	_aligned_free(ptr);
}
#else
void* pvda_test_aligned_alloc(size_t alignment, size_t size);

void* pvda_test_aligned_alloc(size_t alignment, size_t size)
{
	return next_fails() ? NULL : track(aligned_alloc(alignment, size));
}
#endif

// =============================================
// |                                           |
// |            Objects of a backend           |
// |                                           |
// =============================================

static PvdaVirtualTable real;

static PvdaZnxDft* faulty_znx_dft_new(const PvdaBackend* be)
{
	return next_fails() ? NULL : track(real.znx_dft_new(be));
}

static PvdaZnxPrep* faulty_znx_prep_new(const PvdaBackend* be)
{
	return next_fails() ? NULL : track(real.znx_prep_new(be));
}

static PvdaBivDft* faulty_biv_dft_new(const PvdaBackend* be, uint64_t size)
{
	return next_fails() ? NULL : track(real.biv_dft_new(be, size));
}

static PvdaBivPrep* faulty_biv_prep_new(const PvdaBackend* be, uint64_t size)
{
	return next_fails() ? NULL : track(real.biv_prep_new(be, size));
}

static PvdaMatPrep* faulty_mat_prep_new(const PvdaBackend* be, uint64_t nrows, uint64_t ncols)
{
	return next_fails() ? NULL : track(real.mat_prep_new(be, nrows, ncols));
}

static void counted_znx_dft_free(const PvdaBackend* be, PvdaZnxDft* a)
{
	live--;
	real.znx_dft_free(be, a);
}

static void counted_znx_prep_free(const PvdaBackend* be, PvdaZnxPrep* a)
{
	live--;
	real.znx_prep_free(be, a);
}

static void counted_biv_dft_free(const PvdaBackend* be, PvdaBivDft* a)
{
	live--;
	real.biv_dft_free(be, a);
}

static void counted_biv_prep_free(const PvdaBackend* be, PvdaBivPrep* a)
{
	live--;
	real.biv_prep_free(be, a);
}

static void counted_mat_prep_free(const PvdaBackend* be, PvdaMatPrep* a)
{
	live--;
	real.mat_prep_free(be, a);
}

void pvda_test_alloc_hook(PvdaBackend* be)
{
	PVDA_ASSERT(be->vt.znx_dft_new != faulty_znx_dft_new);
	real                 = be->vt;
	be->vt.znx_dft_new   = faulty_znx_dft_new;
	be->vt.znx_dft_free  = counted_znx_dft_free;
	be->vt.znx_prep_new  = faulty_znx_prep_new;
	be->vt.znx_prep_free = counted_znx_prep_free;
	be->vt.biv_dft_new   = faulty_biv_dft_new;
	be->vt.biv_dft_free  = counted_biv_dft_free;
	be->vt.biv_prep_new  = faulty_biv_prep_new;
	be->vt.biv_prep_free = counted_biv_prep_free;
	be->vt.mat_prep_new  = faulty_mat_prep_new;
	be->vt.mat_prep_free = counted_mat_prep_free;
}
