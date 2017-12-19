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

#define Amatrix(inPatch,outPatch,ioperator)    \
   Amatrix_[ (((outPatch)-1) + ((inPatch)-1)*npatches) +  \
             ((ioperator)-1)*( npatches ) *(npatches) ]

#define ld_Amatrix(inPatch,outPatch,ioperator)    \
   ld_Amatrix_[ (((outPatch)-1) + ((inPatch)-1)*npatches) +  \
             ((ioperator)-1)*( npatches ) *(npatches) ]

   for(ipatch=1; ipatch <= npatches; ipatch++) {
      total_left_size += left_patch_size(ipatch);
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
   for(ipatch=1; ipatch <= npatches; ipatch++) {
   for(jpatch=1; jpatch <= npatches; jpatch++) {
      ld_Amatrix( ipatch, jpatch, ioperator) = left_patch_size(ipatch);
      Amatrix(ipatch,jpatch,ioperator) = &(Abatch(ipatch,jpatch,ioperator));
      };
      };
      };





   assert(p_Amatrix_ != NULL );
   assert(p_ld_Amatrix_ != NULL );

   *p_Amatrix_ = Amatrix_;
   *p_ld_Amatrix_ = ld_Amatrix_;

}


