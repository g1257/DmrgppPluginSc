#ifndef SETUP_VBATCH_H
#define SETUP_VBATCH_H 1


#ifdef __cplusplus
extern "C" {
#endif

void setup_vbatch( int noperator,    /* number of connections (INPUT) */
                   int npatches,     /* number of patches (INPUT) */
                   int *left_patch_size_, /* sizes of left patches (INPUT) */
                   int *right_patch_size_, /* sizes of right patches (INPUT) */

                   int **left_patch_start_, /* cumulative sum  of left_patch_size (OUTPUT) */
                   int **right_patch_start_, /* cumulative sum of right_patch_size (OUTPUT) */
                   int **xy_patch_start_, /* cumulative sum of product patch size (OUTPUT) */

                   double **Abatch_,  /* Abatch matrix (OUTPUT) */
                   int *ld_Abatch, /* leading dimension of Abatch matrix (OUTPUT) */
                   double **Bbatch_,  /* Bbatch matrix (OUTPUT) */
                   int *ld_Bbatch, /*  leading dimension of Bbatch matrix (OUTPUT) */

                   double **Amatrix_,  /* array of pointers to small Amat matrices */
                   int *ld_Amatirx_,   /* array of leading dimension of the small Amat matrices */
                   double **Bmatrix_,  /* array of pointers to small Bmat matrices */
                   int *ld_Bmatrix_  /* array of leading dimension of the small Bmat matrices */
                   );


void unsetup_vbatch( double **Abatch_, double **Bbatch_ );

#ifdef __cplusplus
}
#endif

#endif
