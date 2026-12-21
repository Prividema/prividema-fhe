#include "hebits.h"

#include <stdlib.h>
#include <string.h>

#include "common/error_internal.h"
#include "common/math_internal.h"
#include "ggsw_arithmetic.h"
#include "glwe_arithmetic.h"
#include "glwe_ciphertext.h"
#include "glwe_params.h"

int hebits_cmux_unprepared(const PvdaBackend* module, GLWECiphertext* res, const GLWECiphertext* c0,
                           const GLWECiphertext* c1, const GGSWCiphertext* sel, int normalize_sub)
{
	int status = -1;

	GLWECiphertext* tmp_glwe = new_glwe(c1->params);
	CHECK_ALLOC(tmp_glwe, "Allocation failed in unprepared CMux");

	glwe_sub(module, tmp_glwe, c1, c0);
	if (normalize_sub) CHECK_CALL(glwe_normalize(module, tmp_glwe, tmp_glwe), "normalization failed in CMux");
	CHECK_CALL(ggsw_external_product_unprepared(module, res, tmp_glwe, sel), "GGSW external product failed in CMux");
	glwe_add(module, res, res, c0);

	status = 0;
cleanup:
	delete_glwe(tmp_glwe);
	return status;
}

int hebits_cmux(const PvdaBackend* module, GLWECiphertext* res, const GLWECiphertext* c0, const GLWECiphertext* c1,
                const GGSWCiphertextPrep* sel, int normalize_sub)
{
	int status = -1;

	GLWECiphertext* tmp_glwe = new_glwe(c1->params);
	CHECK_ALLOC(tmp_glwe, "Allocation failed in prepared CMux");

	glwe_sub(module, tmp_glwe, c1, c0);
	if (normalize_sub) CHECK_CALL(glwe_normalize(module, tmp_glwe, tmp_glwe), "normalization failed in CMux");
	CHECK_CALL(ggsw_external_product(module, res, tmp_glwe, sel), "GGSW external product failed in CMux");
	glwe_add(module, res, res, c0);

	status = 0;
cleanup:
	delete_glwe(tmp_glwe);
	return status;
}

int hebits_cmux_tree(const PvdaBackend* module, GLWECiphertext* res, GLWECiphertext** src, int inp_cols,
                     const GGSWCiphertextPrep** selectors, int sel_size, int delete_src)
{
	const GLWEParams* aggregation_params = res->params;
	int64_t log_inp_cols                 = pvdai_u64_get_log2_ceil(inp_cols);

	// glwe_tree[l * inp_cols + c] is column c of level l: inefficient, suffices for now
	GLWECiphertext** glwe_tree = calloc((size_t)(log_inp_cols + 1) * (size_t)inp_cols, sizeof(GLWECiphertext*));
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
		glwe_copy(res, src[0]);
		if (delete_src)
		{
			delete_glwe(src[0]);
			src[0] = NULL;
		}
		free(glwe_tree);
		return 0;
	}

	for (int c = 0; c < inp_cols; ++c)
	{
		TREE(0, c) = src[c];
		if (delete_src) src[c] = NULL;
	}

	int used_cols = inp_cols;
	for (int l = 0; l < log_inp_cols; ++l)
	{
		//Init next level
		if (l == log_inp_cols - 1)
			TREE(l + 1, 0) = res;
		else
			for (int c = 0; c < (used_cols + 1) / 2; ++c)
			{
				TREE(l + 1, c) = new_glwe(aggregation_params);
				CHECK_ALLOC(TREE(l + 1, c), "GLWE allocation failed in a CMux tree");
			}

		//CMux
		int c;
		for (c = 0; c < used_cols; c += 2)
		{
			if (c + 1 < used_cols)
			{
				CHECK_CALL(hebits_cmux(module, TREE(l + 1, c / 2), TREE(l, c), TREE(l, c + 1), selectors[l], 0),
				           "CMux failed in a CMux tree");
				CHECK_CALL(glwe_normalize(module, TREE(l + 1, c / 2), TREE(l + 1, c / 2)),
				           "normalization failed in CMux tree");
			}
			else
			{
				glwe_copy(TREE(l + 1, c / 2), TREE(l, c));
			}
		}

		for (c = 0; c < used_cols; ++c)
		{
			if (l != 0 || delete_src)
			{
				delete_glwe(TREE(l, c));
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
			for (int c = 0; c < inp_cols; ++c) delete_glwe(TREE(l, c));
		}
	free(glwe_tree);
	return -1;
#undef TREE
}
