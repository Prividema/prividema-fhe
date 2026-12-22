#include "fault_injection.h"

#include <stddef.h>

#include "adapter/backend_private.h"

typedef int MatPrepFn(const PvdaBackend*, PvdaMatPrep*, const PvdaBivView*, uint64_t, uint64_t, PvdaScratch*);

static MatPrepFn* real_mat_prep;
static int calls;
static int fail_at;

static int failing_mat_prep(const PvdaBackend* module, PvdaMatPrep* res, const PvdaBivView* a, uint64_t nrows,
                            uint64_t ncols, PvdaScratch* scratch)
{
	if (++calls == fail_at) return -1;
	return real_mat_prep(module, res, a, nrows, ncols, scratch);
}

void pvda_test_fault_mat_prep(PvdaBackend* module, int fail_at_call)
{
	if (module->vt.mat_coef_to_prep != failing_mat_prep) real_mat_prep = module->vt.mat_coef_to_prep;
	module->vt.mat_coef_to_prep = failing_mat_prep;
	calls                       = 0;
	fail_at                     = fail_at_call;
}

int pvda_test_fault_calls(void) { return calls; }

void pvda_test_fault_clear(PvdaBackend* module)
{
	if (module->vt.mat_coef_to_prep == failing_mat_prep) module->vt.mat_coef_to_prep = real_mat_prep;
}
