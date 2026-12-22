#include <pvda/pvda.h>

int main(void)
{
	PvdaBackend* be = pvda_backend_new_spqlios(64);
	PvdaZnx* a      = pvda_znx_new(64);
	PvdaBiv* biv    = pvda_biv_new(be, 3, 19);
	if (!be || !a || !biv) return 1;
	for (int i = 0; i < 64; ++i) a->ptr[i] = i - 32;
	int failed = pvda_znx_to_biv(be, &biv->v, a, 20) != PVDA_STATUS_OK;

	PvdaZnxMp* mp = pvda_znx_mp_new(64, 1);
	failed |= !mp || pvda_biv_to_znx_mp(be, mp, &biv->v, 20) != PVDA_STATUS_OK;
	for (int i = 0; !failed && i < 64; ++i) failed = (int64_t)mp->ptr[i] != a->ptr[i];

	pvda_znx_mp_free(mp);
	pvda_biv_free(biv);
	pvda_znx_free(a);
	pvda_backend_free(be);
	return failed;
}
