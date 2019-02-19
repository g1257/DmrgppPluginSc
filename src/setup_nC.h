#ifndef SETUP_NC_H
#define SETUP_NC_H 1

#include "dmrg_types.h"


#ifdef __cplusplus
extern "C" {
#endif

extern
void setup_nC( int noperator,
               int npatches,
               /*
                * ---------
                * intent(in)
                * ---------
                */
               FpType **Amatrix_, int *ld_Amatrix_,
               FpType **Bmatrix_, int *ld_Bmatrix_,
               int left_patch_size_[], /* sizes of left patches (INPUT) */
               int right_patch_size_[], /* sizes of right patches (INPUT) */



               /*
                * --------------------------------
                * intent(out) but assume storage already allocated
                * --------------------------------
                */
               IntegerType nC_[],
               IntegerType gnnz_A_[],
               IntegerType gnnz_B_[]
             );


#ifdef __cplusplus
}
#endif



#endif

