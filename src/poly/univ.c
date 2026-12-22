#include "pvda/poly/univ.h"

#include <math.h>
#include <stdint.h>
#include <stdlib.h>
#include <string.h>

#include "adapter/backend_internal.h"
#include "common/compat_internal.h"
#include "common/log_internal.h"
#include "poly/poly_internal.h"
#include "pvda/common/status.h"

// Allocates the struct and nn zeroed elements of elem_size bytes in one block.
static void* new_univ(size_t struct_size, uint64_t nn, size_t elem_size, void** ptr)
{
	if (nn == 0 || nn > (SIZE_MAX - struct_size) / elem_size) return NULL;
	unsigned char* block = calloc(1, struct_size + nn * elem_size);
	if (!block) return NULL;
	*ptr = block + struct_size;
	return block;
}

PvdaZnx* pvda_znx_new(uint64_t nn)
{
	if (nn == 0 || nn > SIZE_MAX / sizeof(int64_t)) return NULL;
	PvdaZnx* a = malloc(sizeof(PvdaZnx));
	if (!a) return NULL;
	// 64-byte aligned for the backend
	a->ptr = pvdai_mem_new_aligned(64, nn * sizeof(int64_t));
	if (!a->ptr)
	{
		free(a);
		return NULL;
	}
	memset(a->ptr, 0, nn * sizeof(int64_t));
	a->nn = nn;
	return a;
}

void pvda_znx_free(PvdaZnx* a)
{
	if (!a) return;
	pvdai_mem_free_aligned(a->ptr);
	free(a);
}

void pvdai_znx_free_secure(PvdaZnx* a)
{
	if (!a) return;
	pvdai_mem_zero_secure(a->ptr, a->nn * sizeof(int64_t));
	pvda_znx_free(a);
}

PvdaTnx* pvda_tnx_new(uint64_t nn)
{
	void* ptr;
	PvdaTnx* a = new_univ(sizeof(PvdaTnx), nn, sizeof(uint64_t), &ptr);
	if (a) *a = (PvdaTnx){.nn = nn, .ptr = ptr};
	return a;
}

void pvda_tnx_free(PvdaTnx* a) { free(a); }

PvdaRnx* pvda_rnx_new(uint64_t nn)
{
	void* ptr;
	PvdaRnx* a = new_univ(sizeof(PvdaRnx), nn, sizeof(double), &ptr);
	if (a) *a = (PvdaRnx){.nn = nn, .ptr = ptr};
	return a;
}

void pvda_rnx_free(PvdaRnx* a) { free(a); }

PvdaZnxMp* pvda_znx_mp_new(uint64_t nn, uint64_t nb_words)
{
	if (nb_words == 0 || nn > UINT64_MAX / nb_words) return NULL;
	void* ptr;
	PvdaZnxMp* a = new_univ(sizeof(PvdaZnxMp), nn * nb_words, sizeof(uint64_t), &ptr);
	if (a) *a = (PvdaZnxMp){.nn = nn, .nb_words = nb_words, .ptr = ptr};
	return a;
}

void pvda_znx_mp_free(PvdaZnxMp* a) { free(a); }

static int size_mismatch(const char* fn)
{
	return pvdai_log_print_error(PVDA_STATUS_SIZE_MISMATCH, "%s: the numbers of coefficients differ", fn);
}

int pvda_znx_copy(PvdaZnx* res, const PvdaZnx* a)
{
	if (res->nn != a->nn) return size_mismatch(__func__);
	if (res != a) memmove(res->ptr, a->ptr, a->nn * sizeof(int64_t));
	return 0;
}

int pvda_tnx_copy(PvdaTnx* res, const PvdaTnx* a)
{
	if (res->nn != a->nn) return size_mismatch(__func__);
	if (res != a) memmove(res->ptr, a->ptr, a->nn * sizeof(uint64_t));
	return 0;
}

int pvda_rnx_copy(PvdaRnx* res, const PvdaRnx* a)
{
	if (res->nn != a->nn) return size_mismatch(__func__);
	if (res != a) memmove(res->ptr, a->ptr, a->nn * sizeof(double));
	return 0;
}

void pvda_znx_zero(PvdaZnx* res) { memset(res->ptr, 0, res->nn * sizeof(int64_t)); }

void pvda_tnx_zero(PvdaTnx* res) { memset(res->ptr, 0, res->nn * sizeof(uint64_t)); }

void pvda_rnx_zero(PvdaRnx* res)
{
	for (uint64_t i = 0; i < res->nn; ++i) res->ptr[i] = 0.0;
}

int pvda_rnx_to_tnx(PvdaTnx* res, const PvdaRnx* a)
{
	if (res->nn != a->nn) return size_mismatch(__func__);
	for (uint64_t i = 0; i < a->nn; ++i)
	{
		double scaled = ldexp(a->ptr[i] - floor(a->ptr[i]), 64);
		res->ptr[i]   = scaled < 0x1p64 ? (uint64_t)scaled : 0;
	}
	return 0;
}

int pvda_tnx_to_rnx(PvdaRnx* res, const PvdaTnx* a)
{
	if (res->nn != a->nn) return size_mismatch(__func__);
	for (uint64_t i = 0; i < a->nn; ++i) res->ptr[i] = ldexp((double)((int64_t)a->ptr[i]), -64);
	return 0;
}

int pvda_znx_to_znx_mp(PvdaZnxMp* res, const PvdaZnx* a)
{
	if (res->nn != a->nn) return size_mismatch(__func__);
	for (uint64_t p = 0; p < res->nn; ++p)
	{
		uint64_t* coef = res->ptr + p * res->nb_words;
		uint64_t ext   = a->ptr[p] < 0 ? UINT64_MAX : 0;
		coef[0]        = (uint64_t)a->ptr[p];
		for (uint64_t w = 1; w < res->nb_words; ++w) coef[w] = ext;
	}
	return 0;
}

int pvda_znx_mp_to_znx(PvdaZnx* res, const PvdaZnxMp* a)
{
	if (res->nn != a->nn) return size_mismatch(__func__);
	int status = 0;
	for (uint64_t p = 0; p < a->nn; ++p)
	{
		const uint64_t* coef = a->ptr + p * a->nb_words;
		res->ptr[p]          = (int64_t)coef[0];
		uint64_t ext         = res->ptr[p] < 0 ? UINT64_MAX : 0;
		for (uint64_t w = 1; w < a->nb_words; ++w)
			if (coef[w] != ext) status = PVDA_STATUS_INVALID_ARGUMENT;
	}
	return status;
}

PvdaZnxDft* pvda_znx_dft_new(const PvdaBackend* be) { return pvdai_znx_dft_new(be); }

void pvda_znx_dft_free(const PvdaBackend* be, PvdaZnxDft* a) { pvdai_znx_dft_free(be, a); }

int pvda_znx_coef_to_dft(const PvdaBackend* be, PvdaZnxDft* res, const PvdaZnx* a)
{
	return pvdai_znx_coef_to_dft(be, res, a);
}

int pvda_znx_dft_to_coef(const PvdaBackend* be, PvdaZnx* res, const PvdaZnxDft* a)
{
	return pvdai_znx_dft_to_coef(be, res, a, NULL);
}

PvdaZnxPrep* pvda_znx_prep_new(const PvdaBackend* be) { return pvdai_znx_prep_new(be); }

void pvda_znx_prep_free(const PvdaBackend* be, PvdaZnxPrep* a) { pvdai_znx_prep_free(be, a); }

int pvda_znx_coef_to_prep(const PvdaBackend* be, PvdaZnxPrep* res, const PvdaZnx* a)
{
	return pvdai_znx_coef_to_prep(be, res, a);
}
