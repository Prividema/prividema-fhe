#ifndef PVDA_POLY_POLY_INTERNAL_H
#define PVDA_POLY_POLY_INTERNAL_H

#include "pvda/types/poly.h"

#ifdef __cplusplus
extern "C" {
#endif

/** @brief Wipes and frees a polynomial derived from a secret key. Accepts NULL. */
void pvdai_znx_free_secure(PvdaZnx* a);

/** @brief Wipes and frees a bivariate polynomial derived from a secret key. Accepts NULL. */
void pvdai_biv_free_secure(PvdaBiv* a);

#ifdef __cplusplus
}
#endif

#endif
