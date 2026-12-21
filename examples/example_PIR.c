#include <assert.h>
#include <inttypes.h>
#include <math.h>
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>

#include "ggsw_arithmetic.h"
#include "ggsw_ciphertext.h"
#include "ggsw_key.h"
#include "ggsw_params.h"
#include "glwegadget_arithmetic.h"
#include "glwegadget_ciphertext.h"
#include "glwegadget_key.h"
#include "pvda/adapter/backend.h"
#include "pvda/common/log.h"
#include "pvda/glwe/dft.h"
#include "pvda/glwe/glwe.h"
#include "pvda/glwe/params.h"
#include "pvda/glwe/sk.h"
#include "pvda/poly/biv.h"
#include "pvda/poly/univ.h"
#include "schemes/hebits.h"

// Error handling of this example: print a message and jump to a cleanup label
#define CHECK_ALLOC_LABEL(ptr, m, label)         \
	do                                           \
	{                                            \
		if (!(ptr))                              \
		{                                        \
			fprintf(stderr, "error: %s\n", (m)); \
			goto label;                          \
		}                                        \
	} while (0)
#define CHECK_ALLOC(ptr, m) CHECK_ALLOC_LABEL(ptr, m, cleanup)
#define CHECK_CALL_LABEL(expr, m, label)         \
	do                                           \
	{                                            \
		if ((expr) < 0)                          \
		{                                        \
			fprintf(stderr, "error: %s\n", (m)); \
			goto label;                          \
		}                                        \
	} while (0)
#define CHECK_CALL(expr, m) CHECK_CALL_LABEL(expr, m, cleanup)

/**
 * ***************************************************************************
 * @file example_PIR.c
 *
 * OnionPIR example using Half-products:
 *
 * This file contains an example implementation of OnionPIR
 * (or possibly more closely OnionPIRv2) that leverages the double decomposition
 * technique and the base-2K representation together with the half-product.
 *
 * A description of the algorithm used can be found in the relevant documentation
 * page (@ref onionPIR page)
 *
 * See:
 * OnionPIR: https://eprint.iacr.org/2021/1081
 * OnionPIRv2: https://eprint.iacr.org/2025/1142
 *
 *****************************************************************************/

// Matrix dimensions (number of columns, rows and logarithm of the columns)
#define MATRIX_COLS 256
#define LOG2_COLS   8
#define MATRIX_ROWS 256

// How many columns to actually keep in memory
// In a real application, all of them would be either in disk or memory
// However, for development and proof-of-concept, we only use the first
// IN_MEMORY_DFT_COLS and for the rest we reuse a 0 column
// Otherwise, we would quickly run out of memory

#define IN_MEMORY_DFT_COLS 32

// GLWE(and Gadget) parameters
#define NBASE      4096
#define KBASE      1
#define KAPPABASE  18
#define L_TILDE_Q1 4

// Elements in the database are technically in the torus.
// For simplicity, in this example the data we would like to put is
// some number in ZnX mod 2^64 or equivalently TnX
// However, due to the noisy nature of FHE, the result we get at the end
// will have some noise. To avoid that, we would want the data in the DB to
// be BFV-like, that is, have some margin in the LSBs where the noise will
// go and which we then can just discard and round to get an exact value
//
// SHFT_AMT is this margin, in bits. More succinctly, in this OnionPIR proof-of-concept
// we store DB_BITS bits of useful data per coefficient, and everything after that
// is margin for the noise
//
// Even more succinctly, the data in the database belongs in ZnX mod 2^(DB_BITS)
#define DB_BITS  54ll
#define SHFT_AMT (64 - DB_BITS)

// Size of the square submatrix for which we print the DB contents at the beginning
// of the example
#define DB_PRINT_SUBMAT 4
#define DB_PRINT_COEFS  4

// GLWE layout of NBASE, KBASE and KAPPABASE with nb_limbs limbs, exiting on invalid parameters
static PvdaGlweParams glwe_params(uint64_t nb_limbs)
{
	PvdaGlweParams res;
	if (pvda_glwe_params_init(&res, NBASE, KBASE, KAPPABASE, nb_limbs) != 0) exit(1);
	return res;
}

// Decrypts a and prints its first n coefficients, as torus values and rounded to their 64 - shft high bits
static int print_decrypted(const PvdaBackend* module, const PvdaGlweView* a, const PvdaGlweSkPrep* sk, int n, int shft)
{
	PvdaBiv* dec = pvda_biv_new(module, a->params.nb_limbs_mask, a->params.log2_base);
	PvdaTnx* tnx = pvda_tnx_new(a->params.nn);
	int status   = (dec && tnx) ? pvda_glwe_decrypt(module, &dec->v, sk, a) : -1;
	if (status == 0) status = pvda_biv_to_tnx(module, tnx, &dec->v, 0);
	for (int i = 0; status == 0 && i < n; ++i)
		printf("%" PRIx64 " (%" PRIu64 ")  ", tnx->ptr[i], (tnx->ptr[i] + (UINT64_C(1) << (shft - 1))) >> shft);
	printf("\n");
	pvda_biv_free(dec);
	pvda_tnx_free(tnx);
	return status;
}

// Function that generates the data for a certain matrix position
// Replace with desired placeholder for the example, or with actual data
// when going to production
// At present, it places a polynomial with alternating column number and row number coefficients
int onionpir_fill_bivariate_with_matrix_position(const PvdaBackend* module, const PvdaGlweParams* params_glwe,
                                                 const PvdaBivView* biv, int64_t row, int64_t column)
{
	PvdaTnx* test = pvda_tnx_new(params_glwe->nn);
	uint64_t rn   = (row + 1l) << SHFT_AMT;
	uint64_t cn   = (column + 1l) << SHFT_AMT;

	for (int i = 0; i < NBASE; ++i)
	{
		//Sample pattern of alternating column and row number in the polynomial coefficients.
		if (i % 2)
			test->ptr[i] = cn;
		else
			test->ptr[i] = rn;
	}
	if (row < DB_PRINT_SUBMAT && column < DB_PRINT_SUBMAT)
	{
		printf("DB pos %" PRId64 " %" PRId64 " contents:", row + 1, column + 1);
		for (int i = 0; i < DB_PRINT_COEFS; ++i)
			printf("   %" PRIu64 " (%" PRIu64 ")", test->ptr[i], test->ptr[i] >> SHFT_AMT);
		printf("...\n");
	}

	int status = pvda_tnx_to_biv(module, biv, test, 0);

	pvda_tnx_free(test);
	return status;
}

// Creates a matrix-column bivariate polynomial by generating each of its elements and concatenating them
int onionpir_fill_column_with_matrix_position(const PvdaBackend* module, const PvdaGlweParams* params_glwe,
                                              const PvdaBivView* biv, int64_t column, int64_t biv_depth, int64_t rows)
{
	assert(biv->nb_limbs == (uint64_t)(biv_depth * rows));

	for (int i = 0; i < rows; ++i)
	{
		PvdaBivView rowbiv = {.backend   = biv->backend,
		                      .nn        = biv->nn,
		                      .nb_limbs  = (uint64_t)biv_depth,
		                      .log2_base = biv->log2_base,
		                      .stride    = biv->stride,
		                      .ptr       = biv->ptr + biv_depth * biv->stride * i};
		int status         = onionpir_fill_bivariate_with_matrix_position(module, params_glwe, &rowbiv, i, column);
		if (status) return status;
	}
	return 0;
}

// This stores the database columns after being pre-processed ("prepared") for faster operation
// In a real use case, this would not exist as a variable in memory.
// Instead, we would use a memory mapping and it would reside in disk
PvdaBivPrep* columns_prep[IN_MEMORY_DFT_COLS + 1] = {0};

// Retrieve a prepared column. This would be simple pointer arithmetic
// to an mmaped file in disk in a real use case
PvdaBivPrep* onionpir_get_prepared_column(int64_t column)
{
	if (column >= IN_MEMORY_DFT_COLS) return columns_prep[0];
	return columns_prep[column + 1];
}

// Function to pre-process some of the columns of the database
//
// The database is stored in a "prepared" (VMP) format that improves the performance of queries
//
// For the example, only the first IN_MEMORY_DFT_COLS are pre-processed for memory limitation reasons
// Column 0 is stored in columns_prep[1], and so on until columns_prep[IN_MEMORY_DFT_COLS]
// columns_prep[0] is used to store a 0-valued column placeholder used for columns that are
// greater than or equal to IN_MEMORY_DFT_COLS
int prepare_column(const PvdaBackend* module, int64_t column, const PvdaGlweParams* db_params,
                   const GLWEGadgetParams* query1_params)
{
	int status = -1;
	assert(query1_params->l_tilde == db_params->nb_limbs_mask);
	uint64_t total_depth = query1_params->l_tilde * MATRIX_ROWS;
	if (column >= IN_MEMORY_DFT_COLS)
	{
		// If greater than the prepared columns, it should use a 0-valued column
		// If it has not yet been set, do it, otherwise just return
		if (columns_prep[0] == NULL)
		{
			columns_prep[0] = pvda_biv_prep_new(module, total_depth);
			// We do not need to do memset to 0 at this point since new_biv_prep_custom_params already
			// sets the data to 0
			// Unsure if this will change in the future for performance reasons
			// In any case, writing to a prepared polynomial directly might not be supported in platforms
			// where prepared elements, for example, reside in a GPU, etc.
			if (columns_prep[0] == 0)
			{
				fprintf(stderr, "error: prepare column 0-column allocation failed\n");
				return -1;
			}
		}
		return 0;
	}

	// Custom-depth bivariate polynomials, since each "bivariate polynomial" actually corresponds
	// to the concatenation of all the bivariate polynomials in the column
	PvdaBivPrep* pos_biv_prep = pvda_biv_prep_new(module, total_depth);
	PvdaBiv* pos_biv          = pvda_biv_new(module, total_depth, db_params->log2_base);
	CHECK_ALLOC(pos_biv_prep, "column 'bivariate' polynomial (prepared) allocation failed");
	CHECK_ALLOC(pos_biv, "column 'bivariate' polynomial allocation failed");

	columns_prep[column + 1] = pos_biv_prep;

	// Fill a whole column with the data generated or retrieved by the generator functions
	CHECK_CALL(onionpir_fill_column_with_matrix_position(module, db_params, &pos_biv->v, column, query1_params->l_tilde,
	                                                     MATRIX_ROWS),
	           "Filling the onionPIR column failed");

	//Prepare the column
	CHECK_CALL(pvda_biv_coef_to_prep(module, pos_biv_prep, &pos_biv->v, total_depth),
	           "Column preparation (preprocessing) failed");
	status = 0;
cleanup:
	pvda_biv_free(pos_biv);
	return status;
}

// Performs the server tasks in OnionPIR: receive the packed GLWEGadgets,
// unpack them (expand them), do the Half-product per each column, and finally
// select a column with the CMux tree
int onionpir_server(const PvdaBackend* module, const GGSWParams* ggsw_ksk_params, const GLWEGadgetParams* query1_params,
                    const PvdaGlweParams* db_params, const PvdaGlweParams* aggregation_params,
                    const GLWEAutomorphismKeyCollection* auto_key_collection, const GGSWCiphertextPrep** ggsw_ksks,
                    const PvdaGlweView* res, const PvdaGlweView* row_query, const PvdaGlweView* col_query)
{
	(void)db_params;
	int status = -1;

	// New parameters used for the concatenation of GLWEGadgets x Concatenation of rows in column optimisation
	// We have to have a GLWEGadget of depth MATRIX_ROWS times the original depth
	GLWEGadgetParams* mega_params = new_glwegadget_params(query1_params->params_glwe, query1_params->kappa_tilde,
	                                                      query1_params->l_tilde * MATRIX_ROWS);

	// The glwegad_trace is the set of GLWEGadgets, one per row, that encrypt either a 0 or 1 to select a row
	// (note that theoretically, they could encode other values if we wanted a linear combination too)
	// The optimisation used consists in representing said set as a single giant GLWEGadget, since
	// using that we can convert MATRIX_ROWS vector x matrix products plus (MATRIX_ROWS - 1) additions in the DFT domain
	// into a single vector x matrix product, with the dimension of both the matrix and vector being MATRIX_ROWS times as large
	// The theoretical complexity is the same, but reducing it to one operation instead of many can allow for easier optimisation.
	//
	// For example, due to spqlios not having (at present) implementations for addition in the DFT space, we would have had to
	// convert the results of each half-product (vector-matrix product) into coefficient space for aggregation,
	// requiring us to do MATRIX_ROWS DFT-to-coefficient domain conversions instead of a single one at the end
	GLWEGadgetCiphertextPrep* glwegad_trace = new_glwegadget_prep(module, mega_params);

	// Temporary DFT glwe for the result for each column
	PvdaGlweDft* tmp_glwe_dft = pvda_glwe_dft_new(module, aggregation_params);

	CHECK_ALLOC_LABEL(mega_params, "Parameter allocation failed in onionpir server", cleanup1);
	CHECK_ALLOC_LABEL(glwegad_trace, "GLWEGadget trace allocation failed in onionpir server", cleanup1);
	CHECK_ALLOC_LABEL(tmp_glwe_dft, "Temporary GLWE DFT failed in onionpir server", cleanup1);

	// Expand the row selection packed glwegadget into a single, large depth, GLWEGadget
	int st = packed_glwegadget_trace_expand_prepared_single(module, glwegad_trace, query1_params, MATRIX_ROWS,
	                                                        L_TILDE_Q1, row_query, auto_key_collection);
	CHECK_CALL_LABEL(st, "Row trace expansion failed in onionpir server", cleanup1);

	// Half products
	// Due to the optimisation, we only have one per column

	PvdaGlwe* glwe_tree_first_level[MATRIX_COLS] = {0};
	for (int c = 0; c < MATRIX_COLS; ++c)
	{
		glwe_tree_first_level[c] = pvda_glwe_new(module, aggregation_params);
		CHECK_ALLOC_LABEL(glwe_tree_first_level[c], "GLWE allocation failed in onionpir server", cleanup2);
	}
	// We record and report the time spent in the column half-products, since for non-small matrices it is the main performance bottleneck
	struct timespec server_start;
	timespec_get(&server_start, TIME_UTC);

	for (int64_t c = 0; c < MATRIX_COLS; ++c)
	{
		// We do just one half-product per column, and then convert it to coefficient-space for later selection with the CMux tree
		st = glwegadget_half_prod_prepared_to_dft(module, tmp_glwe_dft, glwegad_trace, onionpir_get_prepared_column(c));
		CHECK_CALL_LABEL(st, "Trace by column half-product failed in onionpir server", cleanup2);
		st = pvda_glwe_dft_to_coef(module, &glwe_tree_first_level[c]->v, tmp_glwe_dft);
		CHECK_CALL_LABEL(st, "DFT to coefficient form failed after column half-product in onionpir server", cleanup2);
		st = pvda_glwe_normalize(module, &glwe_tree_first_level[c]->v, &glwe_tree_first_level[c]->v);
		CHECK_CALL_LABEL(st, "normalization failed after column half-product in onionpir server", cleanup2);
	}

	// Delete the row selection gadget to lower peak memory consumption
	delete_glwegadget_prep(glwegad_trace);
	glwegad_trace = NULL;

	struct timespec server_end;
	timespec_get(&server_end, TIME_UTC);

	double ms_elapsed =
	    (server_end.tv_sec - server_start.tv_sec) * 1000 + (server_end.tv_nsec - server_start.tv_nsec) / 1000000;
	printf("HP elapsed time: %.2f ms\n", ms_elapsed);

	// Column selection by a Mux tree. Thus, we have LOG2_COLS selection signals (one signal per level)
	GGSWCiphertextPrep* ggsw_trace[LOG2_COLS] = {0};

	// Expand the column selection packed GLWEGadget into one GGSW per level (LOG2_COLS as many of them)
	// Note that we do not initialize the ggsw_trace contents.
	// The function has support for doing it automatically, which allows it to reduce the memory footprint
	// (see comment in packed_glwegadget_trace_expand_ggsw_prepared)
	//
	// Notable observations:
	// - auto_key_collection are the keys used for automorphisms
	// - ggsw_ksks are GGSW encryptions of the polynomials -sk_i, used to (internally) convert the GLWEGadgets that result of the query
	//   expansion into GGSWs
	st = packed_glwegadget_trace_expand_ggsw_prepared(module, ggsw_trace, ggsw_ksk_params, LOG2_COLS,
	                                                  ggsw_params_l_tilde_a(ggsw_ksk_params), col_query,
	                                                  auto_key_collection, (const GGSWCiphertextPrep**)ggsw_ksks);
	CHECK_CALL_LABEL(st, "Column selection trace expansion failed in onionpir server", cleanup3);

	// CMux selection tree (that is, arbitrary-size CMux)
	// This function can deallocate its input, which we do for memory efficiency reasons
	st = hebits_cmux_tree(module, res, glwe_tree_first_level, MATRIX_COLS, (const GGSWCiphertextPrep**)ggsw_trace,
	                      LOG2_COLS, 1);
	CHECK_CALL_LABEL(st, "CMux tree failed in onionpir server", cleanup3);

	status = 0;
cleanup3:
	for (int i = 0; i < LOG2_COLS; ++i)
	{
		delete_ggsw_prep(ggsw_trace[i]);
	}
cleanup2:
	for (int c = 0; c < MATRIX_COLS; ++c)
	{
		pvda_glwe_free(glwe_tree_first_level[c]);
	}
cleanup1:
	delete_glwegadget_prep(glwegad_trace);
	pvda_glwe_dft_free(tmp_glwe_dft);
	delete_glwegadget_params(mega_params);
	return status;
}

// Setup phase for the client in the protocol: secret and evaluation key generation
int onionpir_client_phase0(PvdaBackend* module, PvdaRng* rng, const PvdaNoise* noise, PvdaGlweSkPrep** sk_prep_out,
                           int sk_bits, const PvdaGlweParams* sk_params,
                           GLWEAutomorphismKeyCollection** auto_key_collection_out,
                           const GLWEGadgetParams* auto_ksk_params, GGSWCiphertextPrep*** ggsw_ksks_out,
                           const GGSWParams* auto_ggsw_params)
{
	int status                                         = -1;
	PvdaGlweSk* sk                                     = pvda_glwe_sk_new(sk_params);
	PvdaGlweSkPrep* sk_prep                            = pvda_glwe_sk_prep_new(module, sk_params);
	GLWEAutomorphismKeyCollection* auto_key_collection = new_automorphism_key_collection(2ul * NBASE);
	GGSWCiphertextPrep** ggsw_ksks = (GGSWCiphertextPrep**)calloc(KBASE, sizeof(GGSWCiphertextPrep*));
	CHECK_ALLOC(sk, "Secret key allocation failed in phase 0 of OnionPIR");
	CHECK_ALLOC(sk_prep, "Prepared secret key allocation failed in phase 0 of OnionPIR");
	CHECK_ALLOC(auto_key_collection, "Allocation failed in phase 0 of onionPIR");
	CHECK_ALLOC(ggsw_ksks, "Allocation failed in phase 0 of onionPIR");

	*sk_prep_out             = sk_prep;
	*auto_key_collection_out = auto_key_collection;
	*ggsw_ksks_out           = ggsw_ksks;

	// Secret key
	CHECK_CALL(pvda_glwe_sk_sample_uniform(rng, sk, sk_bits), "GLWE secret key generation failed in onionpir phase 0");
	pvda_glwe_sk_prepare(module, sk_prep, sk);

	// Automorphism-expand keys
	for (uint64_t i = 1; (1ULL << i) <= NBASE; ++i)
	{
		int64_t p                             = (int64_t)NBASE / (1LL << (i - 1)) + 1;
		GLWEAutomorphismKey* automorphism_key = new_automorphism_key(module, auto_ksk_params);
		CHECK_ALLOC(automorphism_key, "Automorphism key allocation failed in onionpir phase 0");

		int st = glwe_automorphism_key_generate(module, automorphism_key, sk_prep, (int)p, noise);
		glwegadget_key_collection_put_key(
		    auto_key_collection, automorphism_key,
		    p);  // Put key in collection before error checking to avoid memory leak on fail
		CHECK_CALL(st, "Automorphism key computation failed in onionpir phase 0");
	}

	// GGSW(-s) for gadget to GGSW conversion
	CHECK_CALL(glwegadget_to_ggsw_ksk_generate(module, ggsw_ksks, auto_ggsw_params, sk_prep, noise),
	           "GLWEGadget to GGSW KSK generation failed in onionpir phase 0");

	status = 0;
cleanup:
	pvda_glwe_sk_free(sk);
	return status;
}

// Initial client phase: generate the row and column packed GLWEGadgets according to the
// desired row and column to select
int onionpir_client_phase1(const PvdaBackend* module, const PvdaNoise* noise, PvdaGlwe** row_query,
                           PvdaGlwe** col_query, const PvdaGlweSkPrep* sk_prep, int row, int column,
                           const PvdaGlweParams* params_row_query, const PvdaGlweParams* params_col_query,
                           const GLWEGadgetParams* row_query_gad_params, const GLWEGadgetParams* col_query_gad_params)
{
	int status       = -1;
	*row_query       = pvda_glwe_new(module, params_row_query);
	*col_query       = pvda_glwe_new(module, params_col_query);
	PvdaZnx* sel_row = pvda_znx_new(params_row_query->nn);
	PvdaZnx* sel_col = pvda_znx_new(params_col_query->nn);

	CHECK_ALLOC(*row_query, "GLWE allocation failed in onionpir phase 1");
	CHECK_ALLOC(*col_query, "GLWE allocation failed in onionpir phase 1");
	CHECK_ALLOC(sel_row, "Univariate polynomial allocation failed in onionpir phase 1");
	CHECK_ALLOC(sel_col, "Univariate polynomial allocation failed in onionpir phase 1");

	memset(sel_row->ptr, 0, sel_row->nn * sizeof(*sel_row->ptr));
	memset(sel_col->ptr, 0, sel_col->nn * sizeof(*sel_col->ptr));

	uint64_t col_num = column;
	uint64_t row_num = row;

	// Fill sel_col with the binary representation of col_num
	for (int i = 0; i < LOG2_COLS; ++i)
	{
		sel_col->ptr[i] = (int64_t)col_num % 2;
		col_num >>= 1;
	}

	// Set sel_row to be all-zeroes except on the selected row number
	sel_row->ptr[row_num] = 1;

	CHECK_CALL(glwegadget_packed_secret_encrypt(module, &(*row_query)->v, row_query_gad_params, sk_prep, sel_row,
	                                            MATRIX_ROWS, noise),
	           "Row query packing and encryption failed in onionpir phase 1");
	CHECK_CALL(glwegadget_packed_secret_encrypt(module, &(*col_query)->v, col_query_gad_params, sk_prep, sel_col,
	                                            LOG2_COLS, noise),
	           "Column query packing and encryption failed in onionpir phase 1");

	status = 0;
cleanup:
	pvda_znx_free(sel_row);
	pvda_znx_free(sel_col);
	return status;
}

int main(int argc, char* argv[])
{
	pvda_log_set_callback(pvda_log_print_stderr, NULL);
	if (argc != 1 && argc != 3)
	{
		printf(
		    "Usage: example_PIR\n"
		    "       example_PIR row column\n");
		exit(1);
	}

	printf("General parameters: N = %d, k = %d, K = %d\n", NBASE, KBASE, KAPPABASE);
	printf("\n");

	// Every encryption below (keys and queries) uses 16 limbs, that is l_a = 8, so the noise is placed on the
	// 8th limb. sigma is 4 in units of that limb: PVDA_NOISE_UNIFORM_POW2 then samples uniformly in [-4, 4).
	const PvdaNoise noise = {PVDA_NOISE_UNIFORM_POW2, ldexp(1.0, 2 - 8 * KAPPABASE)};
	PvdaBackend* module   = pvda_backend_new_spqlios(NBASE);
	PvdaRng* rng          = pvda_rng_new(pvda_rng_get_default_type(), NULL);
	if (!module || !rng)
	{
		printf("Backend or random generator creation failed\n");
		exit(1);
	}

	// Automorphism keys
	PvdaGlweParams params_glwe_autokey_val    = glwe_params(16);
	const PvdaGlweParams* params_glwe_autokey = &params_glwe_autokey_val;
	GLWEGadgetParams* auto_key_params         = new_glwegadget_params(params_glwe_autokey, KAPPABASE, 8);

	//GGSW keys
	// The GGSW KSKs, and thus the column expansion, use the automorphism key layout
	GGSWParams* auto_ggsw_params = new_ggsw_params(params_glwe_autokey, KBASE, KAPPABASE, 16);

	//Input queries

	//row query (Input GLWEGadget and packed GLWE form)
	PvdaGlweParams params_row_query_val    = glwe_params(16);
	const PvdaGlweParams* params_row_query = &params_row_query_val;
	GLWEGadgetParams* row_query_gad_params = new_glwegadget_params(params_row_query, KAPPABASE, L_TILDE_Q1);
	//col query (Input GLWEGadget and packed GLWE form)
	PvdaGlweParams params_col_query_val    = glwe_params(16);
	const PvdaGlweParams* params_col_query = &params_col_query_val;
	GLWEGadgetParams* col_query_gad_params = new_glwegadget_params(params_col_query, KAPPABASE, 8);

	//Expanded queries (parameters for the unpacked form)
	// row expansion
	PvdaGlweParams row_exp_params_val    = glwe_params(12);
	const PvdaGlweParams* row_exp_params = &row_exp_params_val;
	GLWEGadgetParams* row_exp_gad_params = new_glwegadget_params(row_exp_params, KAPPABASE, L_TILDE_Q1);

	// Parameters used for the aggregation and/or final result for each column after the half-external products
	PvdaGlweParams col_sum_params_val    = glwe_params(12);
	const PvdaGlweParams* col_sum_params = &col_sum_params_val;
	PvdaGlweParams final_params_val      = glwe_params(10);
	const PvdaGlweParams* final_params   = &final_params_val;

	PvdaGlweParams db_params_val    = glwe_params(8);
	const PvdaGlweParams* db_params = &db_params_val;

	//Client phase 0: secret and evaluation key generation
	PvdaGlweSkPrep* sk_prep;
	GLWEAutomorphismKeyCollection* auto_key_collection;
	GGSWCiphertextPrep** ggsw_ksks;

	int st = onionpir_client_phase0(module, rng, &noise, &sk_prep, 2, final_params, &auto_key_collection,
	                                auto_key_params, &ggsw_ksks, auto_ggsw_params);

	CHECK_CALL(st, "OnionPIR phase 0 (key generation) failed");

	uint64_t db_size_bits = DB_BITS * NBASE * MATRIX_ROWS * MATRIX_COLS;

	printf("Database geometry: %d rows x %d columns matrix\n", MATRIX_ROWS, MATRIX_COLS);
	printf("Element size (cleartext): %.1f KiB\n", (double)(DB_BITS * NBASE) / 1024);
	printf("Database size (cleartext): %.1f MiB\n", (double)db_size_bits / 8 / 1024 / 1024);

	uint64_t prep_db_size_bytes =
	    MATRIX_COLS * MATRIX_ROWS * db_params->nb_limbs_mask * db_params->nn * sizeof(int64_t);

	printf("Preprocessed DB size (plaintext in prepared form): %.1f MiB\n", (double)prep_db_size_bytes / 1024 / 1024);
	printf(
	    "Note that for this example, only the first %d columns of the DB are being stored in memory, and all others "
	    "are set to 0\n",
	    IN_MEMORY_DFT_COLS);

	printf("\n");

	printf("Row query size: %.1f KiB\n",
	       (double)(params_row_query->nb_limbs * params_row_query->nn * sizeof(int64_t)) / 1024);
	printf("Column query size: %.1f KiB\n",
	       (double)(params_col_query->nb_limbs * params_col_query->nn * sizeof(int64_t)) / 1024);
	printf("Response size: %.1f KiB\n", (double)(final_params->nb_limbs * final_params->nn * sizeof(int64_t)) / 1024);

	printf("\n");

	// Server pre-processing: generate the database columns
	PvdaGlwe* res = pvda_glwe_new(module, final_params);
	printf("Filling database...\n");
	for (int c = 0; c <= IN_MEMORY_DFT_COLS; ++c)
	{
		st = prepare_column(module, c, db_params, row_exp_gad_params);
		CHECK_CALL(st, "Preprocessing of a column of the OnionPIR database failed");
	}
	printf(
	    "...\nAll the non-zero columns of the %d x %d matrix have been filled. Only a portion has been printed for "
	    "readability\n",
	    MATRIX_ROWS, MATRIX_COLS);

	PvdaGlwe* row_query;
	PvdaGlwe* col_query;

	printf("\nPreparation/preprocessing stage done. You can now perform as many queries to the DB as desired\n");
	while (1)
	{
		//Client phase 1: row and column query generation

		int row, col;

		if (argc == 3)
		{
			row = atoi(argv[1]);
			col = atoi(argv[2]);
		}
		else
		{
			printf("Input the row and column to select, space-separated: ");
			int n_read = scanf("%d %d", &row, &col);
			if (n_read != 2)
			{
				printf("Wrong selection format\n");
				exit(1);
			}
		}

		printf("Selecting row %d, column %d\n", row, col);
		--row;
		--col;

		if (col >= IN_MEMORY_DFT_COLS)
		{
			printf("Note: selected a column that has blank data, expect the output to be 0\n");
		}

		st = onionpir_client_phase1(module, &noise, &row_query, &col_query, sk_prep, row, col, params_row_query,
		                            params_col_query, row_query_gad_params, col_query_gad_params);
		CHECK_CALL(st, "OnionPIR phase 1 (query generation from row and column numbers) failed");

		// Server online phase: receive column and row queries, together with evaluation keys (auto_key_collection and ggsw_ksks)
		// Use OnionPIR to retrieve a single database position in the form of a GLWE

		struct timespec server_start;
		timespec_get(&server_start, TIME_UTC);

		st = onionpir_server(module, auto_ggsw_params, row_exp_gad_params, db_params, col_sum_params,
		                     auto_key_collection, (const GGSWCiphertextPrep**)ggsw_ksks, &res->v, &row_query->v,
		                     &col_query->v);
		CHECK_CALL(st, "OnionPIR server phase failed");

		struct timespec server_end;
		timespec_get(&server_end, TIME_UTC);

		double ms_elapsed =
		    (server_end.tv_sec - server_start.tv_sec) * 1000 + (server_end.tv_nsec - server_start.tv_nsec) / 1000000;

		//Client phase 2: receive and decrypt result (done by print_decrypted)

		printf("Result     encoded (decoded):\n");
		CHECK_CALL(print_decrypted(module, &res->v, sk_prep, 4, SHFT_AMT), "Decryption of the result failed");

		// Compute the online throughput, in terms of bits of useful database data (size of the unprepared database)
		// A throughput of 500MB/s would mean that a query to a database that stores 1GB of data, which might be using,
		// for example, 4GB due to the format used in OnionPIR, would take 2s to return a result
		//
		// Creating the row and column query and decrypting the result is NOT part of this throughput
		double throughput_bits_sec = db_size_bits * 1000 / ms_elapsed;
		printf("Server elapsed time: %.2f ms\n", ms_elapsed);
		printf("Server throughput (cleartext DB MiB per second): %.2f MiB/s\n", throughput_bits_sec / 8 / 1024 / 1024);
		fflush(stdout);

		pvda_glwe_free(row_query);
		row_query = NULL;
		pvda_glwe_free(col_query);
		col_query = NULL;

		if (argc == 3) break;
		printf("\n");
	}

	pvda_glwe_free(res);
	for (int c = 0; c <= IN_MEMORY_DFT_COLS; ++c)
	{
		pvda_biv_prep_free(module, columns_prep[c]);
	}
	delete_automorphism_key_collection(auto_key_collection, 1);
	for (int i = 0; i < KBASE; ++i)
	{
		delete_ggsw_prep(ggsw_ksks[i]);
	}
	free(ggsw_ksks);

	pvda_glwe_sk_prep_free(sk_prep);

	pvda_rng_free(rng);
	pvda_backend_free(module);

	delete_glwegadget_params(auto_key_params);

	delete_ggsw_params(auto_ggsw_params);

	delete_glwegadget_params(row_query_gad_params);
	delete_glwegadget_params(col_query_gad_params);

	delete_glwegadget_params(row_exp_gad_params);

	return 0;

	// In this case, cleanup is the error path and we simply exit the program
cleanup:
	exit(-1);
}
