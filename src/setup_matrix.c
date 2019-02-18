#include <stdlib.h>
#include <assert.h>

#include "dmrg_types.h"
#include "setup_matrix.h"

void setup_matrix( const int noperator, 
                   const int npatches,
                   const int left_patch_size_[],
                   FpType ***p_Amatrix_, 
		   int **p_ld_Amatrix_ )
{
   int ioperator = 0;
   int ipatch = 0;
   int jpatch = 0;
   int total_left_size = 0;

#define left_patch_size( ipatch)  left_patch_size_[(ipatch)-1]

#define Abatch(ipatch,jpatch,ioperator)    \
    Abatch_[ (((ipatch)-1) + ( (jpatch)-1)*nrow_Abatch) + \
            ( (long) ((ioperator)-1)*(nrow_Abatch) * (ncol_Abatch) )]

#define Amatrix(ipatch,jpatch,ioperator)    \
   Amatrix_[ (((ipatch)-1) + ((jpatch)-1)*npatches) +  \
             ((ioperator)-1)*( npatches ) *(npatches) ]

#define ld_Amatrix(ipatch,jpatch,ioperator)    \
   ld_Amatrix_[ (((ipatch)-1) + ((jpatch)-1)*npatches) +  \
             ((ioperator)-1)*( npatches ) *(npatches) ]


   int *left_patch_start_ = (int *) malloc( sizeof(int)*npatches );
   assert( left_patch_start_ != NULL );
#define left_patch_start(ipatch) left_patch_start_[(ipatch)-1]

   int istart = 1;
   for(ipatch=1; ipatch <= npatches; ipatch++) {
      total_left_size += left_patch_size(ipatch);

      left_patch_start(ipatch) = istart;
      istart += left_patch_size(ipatch);
      };

   int nrow_Abatch = total_left_size;
   int ncol_Abatch = total_left_size;
   
   FpType *Abatch_ = (FpType *) malloc( (sizeof( FpType ) * nrow_Abatch) * 
                                           ncol_Abatch * noperator );
   
   assert( Abatch_ != NULL );

   int *ld_Amatrix_ = (int *) malloc( (sizeof(int *) * npatches) *
                                     npatches * noperator );
   assert( ld_Amatrix_ != NULL );

   FpType **Amatrix_ = (FpType **) malloc( (sizeof(FpType *)*npatches) * 
                                          npatches * noperator);

   assert( Amatrix_ != NULL );





   for(ioperator=1; ioperator <= noperator; ioperator++) {
   for(jpatch=1; jpatch <= npatches; jpatch++) {
   for(ipatch=1; ipatch <= npatches; ipatch++) {

      FpType *Amat_ = &(Abatch(ipatch,jpatch,ioperator));

      int ia_start = left_patch_start(ipatch);
      int ja_start = left_patch_start(jpatch);

      int nrow = left_patch_size(ipatch);
      int ncol = left_patch_size(jpatch);
      int ld_Amat = nrow;
#define Amat(i,j) Amat_[ ((i)-1) + ((j)-1)*ld_Amat]

      ld_Amatrix( ipatch, jpatch, ioperator) = left_patch_size(ipatch);
      Amatrix(ipatch,jpatch,ioperator) = Amat_;


      int i=0;
      int j=0;
      for(j=1; j <= ncol; j++) {
      for(i=1; i <= nrow; i++) {
         int ia = (ia_start-1) + i;
         int ja = (ja_start-1) + j;
         double dval = (ia  + (ja-1)*total_left_size); 
         dval += ( (double) (ioperator-1)) *
                 ( (double) total_left_size) *
                 ( (double) total_left_size);
         Amat(i,j) = makeFloat(dval,-dval);
         };
         };
     

      
      };
      };
      };




   free( left_patch_start_ );

   assert(p_Amatrix_ != NULL );
   assert(p_ld_Amatrix_ != NULL );

   *p_Amatrix_ = Amatrix_;
   *p_ld_Amatrix_ = ld_Amatrix_;

}


