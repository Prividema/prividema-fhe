#ifndef PVDA_BM_UTILS
#define PVDA_BM_UTILS

extern "C" {
#include "glwe_params.h"
#include "pvda/adapter/backend.h"
#include "pvda/poly/univ.h"
};

int rnx_random_vec(const PvdaBackend* module, PvdaRnx* res, GLWEParams* params_glwe);

#endif  //PVDA_BM_UTILS
