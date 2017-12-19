#ifndef APPLY_HTARGET_H
#define APPLY_HTARGET_H

#include "dmrg_types.h"

#ifdef __cplusplus
extern "C" {
#endif

extern
void apply_Htarget_vbatch(int noperator,
                          int npatches,
                          IntegerType left_patch_start_[],
                          IntegerType right_patch_start_[],
                          IntegerType xy_patch_start_[],
                          FpType Abatch_[],
                          int ld_Abatch,
                          FpType Bbatch_[],
                          int ld_Bbatch,
                          FpType vin_[],
                          FpType vout_[]);
#ifdef __cplusplus
}
#endif

#endif
