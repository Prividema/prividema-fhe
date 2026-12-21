#include "hebits.h"

#include <stdlib.h>
#include <string.h>

#include "common/error_internal.h"
#include "common/math_internal.h"
#include "ggsw_arithmetic.h"
#include "pvda/glwe/dft.h"
#include "pvda/glwe/glwe.h"
#include "pvda/glwe/params.h"

int hebits_cmux_unprepared(const PvdaBackend* module, const PvdaGlweView* res, const PvdaGlweView* c0,
                           const PvdaGlweView* c1, const GGSWCiphertext* sel, int normalize_sub)
{
	int status = -1;

	PvdaGlwe* tmp_glwe = pvda_glwe_new(module, &c1->params);
	CHECK_ALLOC(tmp_glwe, "Allocation failed in unprepared CMux");

	pvda_glwe_sub(module, &tmp_glwe->v, c1, c0);
	if (normalize_sub)
		CHECK_CALL(pvda_glwe_normalize(module, &tmp_glwe->v, &tmp_glwe->v), "normalization failed in CMux");
	CHECK_CALL(ggsw_external_product_unprepared(module, res, &tmp_glwe->v, sel),
	           "GGSW external product failed in CMux");
	pvda_glwe_add(module, res, res, c0);

	status = 0;
cleanup:
	pvda_glwe_free(tmp_glwe);
	return status;
}

int hebits_cmux(const PvdaBackend* module, const PvdaGlweView* res, const PvdaGlweView* c0, const PvdaGlweView* c1,
                const GGSWCiphertextPrep* sel, int normalize_sub)
{
	int status = -1;

	PvdaGlwe* tmp_glwe = pvda_glwe_new(module, &c1->params);
	CHECK_ALLOC(tmp_glwe, "Allocation failed in prepared CMux");

	pvda_glwe_sub(module, &tmp_glwe->v, c1, c0);
	if (normalize_sub)
		CHECK_CALL(pvda_glwe_normalize(module, &tmp_glwe->v, &tmp_glwe->v), "normalization failed in CMux");
	CHECK_CALL(ggsw_external_product(module, res, &tmp_glwe->v, sel), "GGSW external product failed in CMux");
	pvda_glwe_add(module, res, res, c0);

	status = 0;
cleanup:
	pvda_glwe_free(tmp_glwe);
	return status;
}

int hebits_cmux_tree(const PvdaBackend* module, const PvdaGlweView* res, PvdaGlwe** src, int inp_cols,
                     const GGSWCiphertextPrep** selectors, int sel_size, int delete_src)
{
	const PvdaGlweParams* aggregation_params = &res->params;
	int64_t log_inp_cols                     = pvdai_u64_get_log2_ceil(inp_cols);

	// glwe_tree[l * inp_cols + c] is column c of level l: inefficient, suffices for now
	PvdaGlwe** glwe_tree = calloc((size_t)(log_inp_cols + 1) * (size_t)inp_cols, sizeof(PvdaGlwe*));
#define TREE(l, c) glwe_tree[(l) * inp_cols + (c)]
	CHECK_ALLOC(glwe_tree, "CMux tree allocation failed");

	//Note: this check MUST go after the glwe_tree allocation for correct error handling
	if (sel_size < log_inp_cols)
	{
		RAISE_ERROR("CMux tree with less selection signals than the required for the number of inputs");
	}

	// A single input needs no CMux: the result is the input itself
	if (inp_cols == 1)
	{
		int copy_status = pvda_glwe_copy(module, res, &src[0]->v);
		if (delete_src)
		{
			pvda_glwe_free(src[0]);
			src[0] = NULL;
		}
		free(glwe_tree);
		return copy_status;
	}

	for (int c = 0; c < inp_cols; ++c)
	{
		TREE(0, c) = src[c];
		if (delete_src) src[c] = NULL;
	}

	int used_cols = inp_cols;
	for (int l = 0; l < log_inp_cols; ++l)
	{
		//Init next level, the last one being res
		if (l < log_inp_cols - 1)
			for (int c = 0; c < (used_cols + 1) / 2; ++c)
			{
				TREE(l + 1, c) = pvda_glwe_new(module, aggregation_params);
				CHECK_ALLOC(TREE(l + 1, c), "GLWE allocation failed in a CMux tree");
			}

		//CMux
		int c;
		for (c = 0; c < used_cols; c += 2)
		{
			const PvdaGlweView* out = (l == log_inp_cols - 1) ? res : &TREE(l + 1, c / 2)->v;
			if (c + 1 < used_cols)
			{
				CHECK_CALL(hebits_cmux(module, out, &TREE(l, c)->v, &TREE(l, c + 1)->v, selectors[l], 0),
				           "CMux failed in a CMux tree");
				CHECK_CALL(pvda_glwe_normalize(module, out, out), "normalization failed in CMux tree");
			}
			else
			{
				CHECK_CALL(pvda_glwe_copy(module, out, &TREE(l, c)->v), "copy failed in CMux tree");
			}
		}

		for (c = 0; c < used_cols; ++c)
		{
			if (l != 0 || delete_src)
			{
				pvda_glwe_free(TREE(l, c));
				TREE(l, c) = 0;
			}
		}
		used_cols = (used_cols + 1) / 2;
	}

	free(glwe_tree);
	return 0;
cleanup:
	//Cleanup logic depends on whether we want to remove the first row or not
	if (glwe_tree)
		for (int l = delete_src ? 0 : 1; l < log_inp_cols; ++l)
		{
			for (int c = 0; c < inp_cols; ++c) pvda_glwe_free(TREE(l, c));
		}
	free(glwe_tree);
	return -1;
#undef TREE
}
