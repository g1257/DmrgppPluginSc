#ifndef SETUP_SPARSE_BATCH_H
#define SETUP_SPARSE_BATCH_H 1


#include "dmrg_types.h"


#ifdef __cplusplus
extern "C" {
#endif

extern
void setup_sparse_batch( 
                   IntegerType noperator,    /* number of connections (INPUT) */
                   IntegerType npatches,     /* number of patches (INPUT) */

                   /*
                    ----------
                    IntegerTypeent(in)
                    ----------
                    */
                   IntegerType *left_patch_size_, /* sizes of left patches (INPUT) */
                   IntegerType *right_patch_size_, /* sizes of right patches (INPUT) */

                   FpType **Amatrix_,  /* array of poIntegerTypeers to small Amat matrices */
                   IntegerType *ld_Amatirx_,   /* array of leading dimension of the small Amat matrices */
                   FpType **Bmatrix_,  /* array of poIntegerTypeers to small Bmat matrices */
                   IntegerType *ld_Bmatrix_,  /* array of leading dimension of the small Bmat matrices */

                   

                   /*
                    -----------
                    IntegerTypeent(out)
                    -----------
                    */

                   IntegerType **left_patch_start_, /* cumulative sum  of left_patch_size (OUTPUT) */
                   IntegerType **right_patch_start_, /* cumulative sum of right_patch_size (OUTPUT) */
                   IntegerType **xy_patch_start_, /* cumulative sum of product patch size (OUTPUT) */

                   IntegerType **pnC,

                   FpType ***pgAbatch, 
                   IntegerType **pld_gAbatch,

                   FpType ***pgBbatch, 
                   IntegerType **pld_gBbatch

                    );

extern
void unsetup_sparse_batch( 
                     IntegerType **p_left_patch_start,
                     IntegerType **p_right_patch_start,
                     IntegerType **p_xy_patch_start,

                     IntegerType **pnC,
                     FpType ***pgAbatch, IntegerType **pld_gAbatch,
                     FpType ***pgBbatch, IntegerType **pld_gBbatch

                     );
#ifdef __cplusplus
}
#endif



#endif
