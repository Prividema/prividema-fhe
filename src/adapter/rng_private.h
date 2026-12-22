#ifndef PVDA_ADAPTER_RNG_PRIVATE_H
#define PVDA_ADAPTER_RNG_PRIVATE_H

#include <stddef.h>
#include <stdint.h>

#include "pvda/adapter/rng.h"

/**
 * @file rng_private.h
 *
 * @brief Internals of PvdaRng: the virtual table that dispatches each distribution to the implementation.
 */

/**
 * @brief RNG virtual table.
 *
 * An implementation must provide bytes. The distribution entries are first filled with the generic implementations
 * of rng_generic.c (built on bytes). An implementation can then override any of them.
 */
typedef struct pvda_rng_virtual_table
{
	int (*bytes)(PvdaRng* rng, void* buf, size_t n);  ///< mandatory
	int (*uniform_pow2)(PvdaRng* rng, int64_t* res, uint64_t n, uint64_t nb_bits);
	int (*uniform)(PvdaRng* rng, int64_t* res, uint64_t n, int64_t low, int64_t high);
	int (*binary)(PvdaRng* rng, int64_t* res, uint64_t n);
	int (*binomial)(PvdaRng* rng, int64_t* res, uint64_t n, uint64_t eta);
	int (*normal)(PvdaRng* rng, double* res, uint64_t n, double mu, double sigma);

	/** @brief Frees the implementation state (NULL if the implementation has no state). */
	void (*free_state)(void* state);
} PvdaRngVirtualTable;

struct pvda_rng
{
	PvdaRngVirtualTable vt;
	PvdaRngType type;
	int seeded;   ///< 1 if deterministic (seeded), 0 if drawing from the system source
	void* state;  ///< Implementation state (e.g. keystream state when seeded), owned
};

/** @brief Fills the distribution entries of vt with the generic implementations built on vt->bytes. */
void pvdai_rng_init_generic(PvdaRngVirtualTable* vt);

#endif
