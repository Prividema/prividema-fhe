
#include <math.h>

#include "ggsw_params.h"
#include "pvda/glwe/params.h"
#include "pvda_test.h"
#include "test_utils.h"

#define NBASE            1024
#define KBASE            8
#define KAPPABASE        4
#define NLIMBSBASE       45

#define K_TILDEBASE      1
#define KAPPA_TILDEBASE  4
#define NLIMBS_TILDEBASE 10
#define L_TILDEBASE      NLIMBS_TILDEBASE / (K_TILDEBASE + 1)

//! COMMON PART (begin)

//! bivGGSW Part (begin)

// Test ggsw_normalize
PVDA_TEST(new_ggsw_params, basic)
{
	PvdaGlweParams params_glwe_val    = pvda_test_glwe_params(NBASE, KBASE, KAPPABASE, NLIMBSBASE);
	const PvdaGlweParams* params_glwe = &params_glwe_val;
	GGSWParams* params_ggsw           = new_ggsw_params(params_glwe, K_TILDEBASE, KAPPA_TILDEBASE, NLIMBS_TILDEBASE);

	PVDA_ASSERT(params_ggsw != NULL);

	delete_ggsw_params(params_ggsw);
}
