#include "ggsw_utils.h"

#include <math.h>
#include <stdint.h>

#include "adapter/backend_internal.h"
#include "pvda/glwe/glwe.h"
#include "pvda/poly/biv.h"
#include "pvda/poly/univ.h"
#include "pvda_test.h"
#include "test_utils.h"

/** @brief Asserts that row decrypts under sk to expected * 2^-shift, as a rational polynomial. */
static void check_row(const PvdaBackend* module, const PvdaGlweView* row, const PvdaGlweSkPrep* sk,
                      const PvdaZnx* expected, int64_t shift, double max_err, double critical_err)
{
	const PvdaGlweParams* p = &row->params;
	PvdaBiv* phase          = pvda_biv_new(module, p->nb_limbs_mask, p->log2_base);
	PvdaRnx* observed       = pvda_rnx_new(p->nn);
	PvdaRnx* wanted         = pvda_rnx_new(p->nn);
	PVDA_ASSERT(phase && observed && wanted);
	PVDA_ASSERT(pvda_glwe_decrypt(module, &phase->v, sk, row) == 0);
	PVDA_ASSERT(pvda_biv_to_rnx(module, observed, &phase->v, 0) == 0);
	for (uint64_t c = 0; c < p->nn; c++) wanted->ptr[c] = ldexp((double)expected->ptr[c], -(int)shift);
	pvda_assert_polynomial_distance(p, observed, wanted, max_err, critical_err);
	pvda_biv_free(phase);
	pvda_rnx_free(observed);
	pvda_rnx_free(wanted);
}

void check_ggsw(const PvdaBackend* module, const PvdaGgsw* ggsw, const PvdaGlweSkPrep* sk, const PvdaZnx* expected,
                double max_err, double critical_err)
{
	const PvdaGlweParams* in = &ggsw->params.in;
	uint64_t nn              = in->nn;
	PvdaZnxDft* m_s_dft      = pvda_znx_dft_new(module);
	PvdaZnxDft* m_dft        = pvda_znx_dft_new(module);
	PvdaZnx* m_s             = pvda_znx_new(nn);
	PVDA_ASSERT(m_s_dft && m_dft && m_s);
	PVDA_ASSERT(pvda_znx_coef_to_dft(module, m_dft, expected) == 0);
	for (uint64_t r = 0; r < in->nb_limbs; ++r)
	{
		uint64_t j = r % (in->k + 1);
		uint64_t i = r / (in->k + 1);
		// Row (j, i) holds -m * s_j * 2^-(i+1)K for j < k and m * 2^-(i+1)K for j = k
		if (j < in->k)
		{
			PVDA_ASSERT(pvdai_biv_dft_svp(module, pvdai_znx_dft_view(module, m_s_dft), 1,
			                              pvda_glwe_sk_prep_get_poly(sk, j), pvdai_znx_dft_view_const(module, m_dft),
			                              1) == 0);
			PVDA_ASSERT(pvda_znx_dft_to_coef(module, m_s, m_s_dft) == 0);
			for (uint64_t c = 0; c < nn; ++c) m_s->ptr[c] = -m_s->ptr[c];
		}
		PvdaGlweView row = pvda_ggsw_get_row(ggsw, j, i);
		check_row(module, &row, sk, j < in->k ? m_s : expected, (int64_t)(in->log2_base * (i + 1)), max_err,
		          critical_err);
	}
	pvda_znx_dft_free(module, m_s_dft);
	pvda_znx_dft_free(module, m_dft);
	pvda_znx_free(m_s);
}

void check_gadget(const PvdaBackend* module, const PvdaGadget* gadget, const PvdaGlweSkPrep* sk,
                  const PvdaZnx* expected, double max_err, double critical_err)
{
	for (uint64_t i = 0; i < gadget->params.nb_limbs; ++i)
	{
		PvdaGlweView row = pvda_gadget_get_row(gadget, i);
		check_row(module, &row, sk, expected, (int64_t)(gadget->params.log2_base * (i + 1)), max_err, critical_err);
	}
}

int64_t info_bits_half_prod(const PvdaGlweParams* params_glwe, const PvdaGadgetParams* params_gadget)
{
	int64_t bits = (int64_t)(params_glwe->log2_base * params_glwe->nb_limbs_body);
	bits -= (int64_t)ceil(log2((double)params_glwe->nn));
	bits -= (int64_t)ceil(log2((double)(params_glwe->nn * params_gadget->nb_limbs)));
	return bits - 2;
}
