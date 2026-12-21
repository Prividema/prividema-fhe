#ifndef HEFP_PRIVATE
#define HEFP_PRIVATE

#include "pvda/adapter/backend.h"
#include "pvda/common/complex.h"

void hefp_encode_slow_internal(double* out, uint64_t n, PvdaComplex* in);
void hefp_decode_slow_internal(PvdaComplex* out, uint64_t n, double* in);
int hefp_encode_internal(const PvdaBackend* module, double* out, uint64_t slots, PvdaComplex* in, int inplace);
int hefp_decode_internal(const PvdaBackend* module, PvdaComplex* out, uint64_t slots, double* in);
int hefp_decode_fft(const PvdaBackend* module, PvdaComplex* inout, uint64_t slots);

#endif
