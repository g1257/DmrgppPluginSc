#ifndef SETUP_VBATCH_H
#define SETUP_VBATCH_H 1


#include "dmrg_types.h"

#if  defined(USE_COMPLEX_Z) 
#define ABS(x) std::abs(x)
#elif defined(USE_COMPLEX_C)
#define ABS(x) cabsf(x)
#elif defined(USE_FLOAT)
#define ABS(x) fabsf(x)
#else
#define ABS(x) fabs(x)
#endif



#ifdef __cplusplus
extern "C" {
#endif

extern
void setup_vbatch( IntegerType noperator,    /* number of connections (INPUT) */
                   IntegerType npatches,     /* number of patches (INPUT) */
                   IntegerType *left_patch_size_, /* sizes of left patches (INPUT) */
                   IntegerType *right_patch_size_, /* sizes of right patches (INPUT) */

                   IntegerType **left_patch_start_, /* cumulative sum  of left_patch_size (OUTPUT) */
                   IntegerType **right_patch_start_, /* cumulative sum of right_patch_size (OUTPUT) */
                   IntegerType **xy_patch_start_, /* cumulative sum of product patch size (OUTPUT) */

                   FpType **Abatch_,  /* Abatch matrix (OUTPUT) */
                   IntegerType *ld_Abatch, /* leading dimension of Abatch matrix (OUTPUT) */

                   FpType **Bbatch_,  /* Bbatch matrix (OUTPUT) */
                   IntegerType *ld_Bbatch, /*  leading dimension of Bbatch matrix (OUTPUT) */

                   FpType **Amatrix_,  /* array of pointers to small Amat matrices */
                   IntegerType *ld_Amatirx_,   /* array of leading dimension of the small Amat matrices */
                   FpType **Bmatrix_,  /* array of pointers to small Bmat matrices */
                   IntegerType *ld_Bmatrix_  /* array of leading dimension of the small Bmat matrices */
                   );


extern
void unsetup_vbatch( 

                     IntegerType **left_patch_start,
                     IntegerType **right_patch_start,
                     IntegerType **xy_patch_start,

                     FpType **Abatch_, 
                     FpType **Bbatch_
                      );

#ifdef __cplusplus
}
#endif



#endif
