#ifndef PVDA_BM_UTILS
#define PVDA_BM_UTILS

extern "C" {
#include "pvda/adapter/backend.h"
#include "pvda/adapter/rng.h"
#include "pvda/ggsw/params.h"
#include "pvda/glwe/glwe.h"
#include "pvda/glwe/params.h"
#include "pvda/glwe/sk.h"
#include "pvda/poly/sample.h"
#include "pvda/poly/univ.h"
};

/** @brief The GLWE layout of the given sizes, aborting on invalid sizes. */
PvdaGlweParams bm_glwe_params(uint64_t nn, uint64_t k, uint64_t log2_base, uint64_t nb_limbs);

/** @brief The GGSW layout of in and row, aborting on invalid layouts. */
PvdaGgswParams bm_ggsw_params(const PvdaGlweParams* in, const PvdaGlweParams* row);

/** @brief The gadget layout of nb_limbs rows of layout row, aborting on invalid sizes. */
PvdaGadgetParams bm_gadget_params(const PvdaGlweParams* row, uint64_t log2_base, uint64_t nb_limbs);

/** @brief The random generator shared by the benchmarks, aborting if it cannot be created. */
PvdaRng* bm_rng();

int bm_rnx_random_vec(PvdaRnx* res, const PvdaGlweParams* params_glwe);

/** @brief Encrypts a TnX or RnX message, converted to a bivariate of the mask's limbs. */
int bm_glwe_encrypt_tnx(const PvdaBackend* module, const PvdaGlweView* res, const PvdaGlweSkPrep* sk, const PvdaTnx* m,
                        const PvdaNoise* noise);
int bm_glwe_encrypt_rnx(const PvdaBackend* module, const PvdaGlweView* res, const PvdaGlweSkPrep* sk, const PvdaRnx* m,
                        const PvdaNoise* noise);

#endif  //PVDA_BM_UTILS
