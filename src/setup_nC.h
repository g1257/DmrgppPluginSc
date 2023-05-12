#ifndef SETUP_NC_H
#define SETUP_NC_H 1

#include "dmrg_types.h"


#ifdef __cplusplus
extern "C" {
#endif

extern
void setup_nC( IntegerType noperator,
               IntegerType npatches,
               /*
                * ---------
                * IntegerTypeent(in)
                * ---------
                */
               FpType **Amatrix_, IntegerType *ld_Amatrix_,
               FpType **Bmatrix_, IntegerType *ld_Bmatrix_,
               IntegerType left_patch_size_[], /* sizes of left patches (INPUT) */
               IntegerType right_patch_size_[], /* sizes of right patches (INPUT) */



               /*
                * --------------------------------
                * IntegerTypeent(out) but assume storage already allocated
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

