#include "pvda/hebits/cmux.h"

#include <stdlib.h>

#include "common/error_internal.h"
#include "common/math_internal.h"
#include "pvda/common/status.h"

int pvda_hebits_cmux(const PvdaBackend* be, const PvdaGlweView* res, const PvdaGlweView* a, const PvdaGlweView* b,
                     const PvdaGgswPrep* sel, int normalize)
{
	PvdaStatus status = PVDA_STATUS_OK;
	PvdaGlwe* diff    = NULL;
	PvdaGlwe* prod    = NULL;
	if (sel->params.in.nn != pvda_backend_get_nn(be))
		PVDA_FAIL(PVDA_STATUS_SIZE_MISMATCH, "pvda_hebits_cmux: sel and backend ring dimensions differ");
	if (res->params.nn != pvda_backend_get_nn(be))
		PVDA_FAIL(PVDA_STATUS_SIZE_MISMATCH, "pvda_hebits_cmux: res and backend ring dimensions differ");
	if (a->params.nn != pvda_backend_get_nn(be) || b->params.nn != pvda_backend_get_nn(be))
		PVDA_FAIL(PVDA_STATUS_SIZE_MISMATCH, "pvda_hebits_cmux: input and backend ring dimensions differ");
	// Normalized with all its limbs, for the carries of the limbs that the product drops
	const PvdaGlweParams* longest = a->params.nb_limbs > b->params.nb_limbs ? &a->params : &b->params;
	diff                          = pvda_glwe_new(be, normalize ? longest : &sel->params.in);
	PVDA_TRY_ALLOC(diff);
	PVDA_TRY(pvda_glwe_sub(be, &diff->v, b, a));
	if (normalize) PVDA_TRY(pvda_glwe_normalize(be, &diff->v, &diff->v));

	const PvdaGlweView* out = res;
	if (res->ptr == a->ptr)
	{
		// a is still needed after the product
		prod = pvda_glwe_new(be, &res->params);
		PVDA_TRY_ALLOC(prod);
		out = &prod->v;
	}
	PVDA_TRY(pvda_glwe_external_product(be, out, &diff->v, sel));
	PVDA_TRY(pvda_glwe_add(be, res, out, a));
cleanup:
	pvda_glwe_free(prod);
	pvda_glwe_free(diff);
	return status;
}

/** @brief The arguments of a CMux tree and its temporaries. */
typedef struct
{
	const PvdaBackend* be;
	const PvdaGlweView* a;
	uint64_t n;
	const PvdaGgswPrep* const* sel;
	PvdaGlwe** tmp;  ///< tmp[l] holds a node of level l while its sibling is computed, for l >= 1
} CmuxTree;

/**
 * @brief res = node c of a level. The nodes of level 0 are the inputs, and node c of level l + 1 selects between the
 * nodes 2c and 2c + 1 of level l.
 *
 * res is written only once all the inputs of the node but its last two are read, so it can be any of them.
 */
static int get_node(const CmuxTree* tree, const PvdaGlweView* res, uint64_t level, uint64_t c)
{
	PvdaStatus status = PVDA_STATUS_OK;
	// Without a second child, the node is its first child. Node c of a level covers the inputs from c * 2^level
	while (level > 0 && ((2 * c + 1) << (level - 1)) >= tree->n)
	{
		level -= 1;
		c *= 2;
	}
	if (level == 0)
	{
		PVDA_TRY(pvda_glwe_copy(tree->be, res, &tree->a[c]));
		goto cleanup;
	}
	const PvdaGlweView* first  = &tree->a[2 * c];
	const PvdaGlweView* second = &tree->a[2 * c + 1];
	if (level > 1)
	{
		first  = &tree->tmp[level - 1]->v;
		second = res;
		PVDA_TRY(get_node(tree, first, level - 1, 2 * c));
		PVDA_TRY(get_node(tree, second, level - 1, 2 * c + 1));
	}
	PVDA_TRY(pvda_hebits_cmux(tree->be, res, first, second, tree->sel[level - 1], 0));
	PVDA_TRY(pvda_glwe_normalize(tree->be, res, res));
cleanup:
	return status;
}

int pvda_hebits_cmux_tree(const PvdaBackend* be, const PvdaGlweView* res, const PvdaGlweView* a, uint64_t n,
                          const PvdaGgswPrep* const* sel, uint64_t nb_sel)
{
	PvdaStatus status = PVDA_STATUS_OK;
	PvdaGlwe** tmp    = NULL;
	uint64_t depth    = 0;
	if (n == 0) PVDA_FAIL(PVDA_STATUS_INVALID_ARGUMENT, "pvda_hebits_cmux_tree: no input");
	if (res->params.nn != pvda_backend_get_nn(be))
		PVDA_FAIL(PVDA_STATUS_SIZE_MISMATCH, "pvda_hebits_cmux_tree: res and backend ring dimensions differ");
	for (uint64_t i = 0; i < n; ++i)
	{
		if (a[i].params.nn != pvda_backend_get_nn(be))
			PVDA_FAIL(PVDA_STATUS_SIZE_MISMATCH, "pvda_hebits_cmux_tree: input and backend ring dimensions differ");
		if (a[i].backend != be)
			PVDA_FAIL(PVDA_STATUS_INVALID_ARGUMENT, "pvda_hebits_cmux_tree: an input belongs to another backend");
	}
	depth = pvdai_u64_get_log2_ceil(n);
	if (nb_sel < depth)
		PVDA_FAIL(PVDA_STATUS_INVALID_ARGUMENT, "pvda_hebits_cmux_tree: fewer than ceil(log2(n)) selection bits");

	tmp = calloc(depth + 1, sizeof(PvdaGlwe*));
	PVDA_TRY_ALLOC(tmp);
	for (uint64_t l = 1; l < depth; ++l)
	{
		tmp[l] = pvda_glwe_new(be, &res->params);
		PVDA_TRY_ALLOC(tmp[l]);
	}

	CmuxTree tree = {.be = be, .a = a, .n = n, .sel = sel, .tmp = tmp};
	PVDA_TRY(get_node(&tree, res, depth, 0));
cleanup:
	for (uint64_t l = 1; tmp && l < depth; ++l) pvda_glwe_free(tmp[l]);
	free(tmp);
	return status;
}
