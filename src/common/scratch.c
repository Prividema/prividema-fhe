#include "pvda/common/scratch.h"

#include <stdint.h>
#include <stdlib.h>

#include "common/compat_internal.h"
#include "common/scratch_internal.h"

#define SCRATCH_ALIGN 64

// Returned for zero-byte takes, which use no memory
static _Alignas(SCRATCH_ALIGN) unsigned char empty[SCRATCH_ALIGN];

struct pvda_scratch
{
	unsigned char* base;
	size_t size;  ///< multiple of SCRATCH_ALIGN
	size_t used;
};

size_t pvdai_scratch_bytes(size_t bytes)
{
	if (bytes > SIZE_MAX - (SCRATCH_ALIGN - 1)) return SIZE_MAX;
	return (bytes + SCRATCH_ALIGN - 1) / SCRATCH_ALIGN * SCRATCH_ALIGN;
}

PvdaScratch* pvda_scratch_new(size_t bytes)
{
	size_t size = pvdai_scratch_bytes(bytes);
	if (size == SIZE_MAX) return NULL;

	PvdaScratch* scratch = malloc(sizeof(*scratch));
	if (!scratch) return NULL;
	scratch->base = pvdai_mem_new_aligned(SCRATCH_ALIGN, size);
	if (!scratch->base)
	{
		free(scratch);
		return NULL;
	}
	scratch->size = size;
	scratch->used = 0;
	return scratch;
}

void pvda_scratch_free(PvdaScratch* scratch)
{
	if (!scratch) return;
	pvdai_mem_free_aligned(scratch->base);
	free(scratch);
}

void* pvdai_scratch_take(PvdaScratch* scratch, size_t bytes, size_t* mark)
{
	*mark = scratch ? scratch->used : 0;
	if (bytes == 0) return empty;
	if (!scratch) return pvdai_mem_new_aligned(SCRATCH_ALIGN, bytes);

	size_t need = pvdai_scratch_bytes(bytes);
	if (need > scratch->size - scratch->used) return NULL;
	*mark = scratch->used;
	scratch->used += need;
	return scratch->base + *mark;
}

void pvdai_scratch_release(PvdaScratch* scratch, void* buf, size_t mark)
{
	if (buf == empty) return;
	if (!scratch)
	{
		pvdai_mem_free_aligned(buf);
		return;
	}
	if (buf) scratch->used = mark;
}
