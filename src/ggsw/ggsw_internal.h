#ifndef PVDA_GGSW_GGSW_INTERNAL_H
#define PVDA_GGSW_GGSW_INTERNAL_H

#include "pvda/ggsw/params.h"

#ifdef __cplusplus
extern "C" {
#endif

/** @brief 0 if params is a layout pvda_ggsw_params_init can produce, else PVDA_STATUS_INVALID_ARGUMENT. */
int pvdai_ggsw_params_check(const PvdaGgswParams* params);

/** @brief 0 if params is a layout pvda_gadget_params_init can produce, else PVDA_STATUS_INVALID_ARGUMENT. */
int pvdai_gadget_params_check(const PvdaGadgetParams* params);

#ifdef __cplusplus
}
#endif

#endif
