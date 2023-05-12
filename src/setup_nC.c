#include <stdlib.h>
#include <assert.h>
#include "dmrg_types.h"
#include <math.h>

#include "dmrg_vbatch.h"
#include "setup_nC.h"


#ifndef MIN
#define MIN(x,y)  (((x) < (y))?(x):(y))
#endif


#define index3(ipatch,jpatch,ioperator) \
   (  (  ((ipatch)-1) + (((jpatch)-1)*(npatches))  ) + \
         ( ((ioperator)-1)*((npatches)*(npatches)) )   )

#define gnnz_A(ipatch,jpatch,ioperator)  gnnz_A_[index3(ipatch,jpatch,ioperator)]

#define gnnz_B(ipatch,jpatch,ioperator) gnnz_B_[ index3(ipatch,jpatch,ioperator)]

#define Amatrix(ipatch,jpatch,ioperator) Amatrix_[  index3(ipatch,jpatch,ioperator) ]
#define Bmatrix(ipatch,jpatch,ioperator) Bmatrix_[  index3(ipatch,jpatch,ioperator) ]

#define ld_Amatrix(ipatch,jpatch,ioperator) ld_Amatrix_[  index3(ipatch,jpatch,ioperator) ]
#define ld_Bmatrix(ipatch,jpatch,ioperator) ld_Bmatrix_[  index3(ipatch,jpatch,ioperator) ]



#define nC(i,j)  nC_[ indx2f(i,j,npatches)]

#define left_patch_size(ipatch) left_patch_size_[ (ipatch)-1]
#define right_patch_size(ipatch) right_patch_size_[ (ipatch)-1]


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
             )

{
   const IntegerType idebug = 1;

   IntegerType ipatch = 0;
   IntegerType jpatch = 0;
   IntegerType ioperator = 0;

   for(jpatch=1; jpatch <= npatches; jpatch++) {
   for(ipatch=1; ipatch <= npatches; ipatch++) {
     nC(ipatch,jpatch) = 0;
     };
     };



   for(ioperator=1; ioperator <= noperator; ioperator++) {
   for(jpatch=1; jpatch <= npatches; jpatch++) {
   for(ipatch=1; ipatch <= npatches; ipatch++) {

#define Amat(i,j)  Amat_[indx2f(i,j,ld_Amat)]
#define Bmat(i,j)  Bmat_[indx2f(i,j,ld_Bmat)]
      FpType *Amat_ = Amatrix(ipatch,jpatch,ioperator);
      FpType *Bmat_ = Bmatrix(ipatch,jpatch,ioperator);
      IntegerType ld_Amat = ld_Amatrix(ipatch,jpatch,ioperator);
      IntegerType ld_Bmat = ld_Bmatrix(ipatch,jpatch,ioperator);

      IntegerType nrowA = left_patch_size(ipatch);
      IntegerType ncolA = left_patch_size(jpatch);
 
      IntegerType nrowB = right_patch_size(ipatch);
      IntegerType ncolB = right_patch_size(jpatch);
      
      IntegerType nnz_Amat = 0;
      IntegerType nnz_Bmat = 0;

      /*
       --------------------------------------------------------------
       Note: treat a NULL poIntegerTypeer as poIntegerTypeer to a matrix of all zeros
       --------------------------------------------------------------
       */
      if (Amat_ == NULL) {
          nnz_Amat = 0;
          }
      else {
          IntegerType ia = 0;
          IntegerType ja = 0;
          for(ja=1; ja <= ncolA; ja++) {
          for(ia=1; ia <= nrowA; ia++) {
               nnz_Amat += ((Amat(ia,ja) == FpType(0))? 0 : 1);
               };
               };
          };
 
      if (Bmat_ == NULL) {
         nnz_Bmat = 0;
         }
      else {
         IntegerType ib = 0;
         IntegerType jb = 0;
         for(jb=1; jb <= ncolB; jb++) {
         for(ib=1; ib <= nrowB; ib++) {
             nnz_Bmat += ((Bmat(ib,jb) == FpType(0)) ? 0 : 1);
             };
             };
          };
      gnnz_A(ipatch,jpatch,ioperator) = nnz_Amat;
      gnnz_B(ipatch,jpatch,ioperator) = nnz_Bmat;

      IntegerType is_zero_Amat = (nnz_Amat == 0);
      IntegerType is_zero_Bmat = (nnz_Bmat == 0);
      if (is_zero_Amat || is_zero_Bmat) {
         /*
          ---------------------------------------------------------
          ignore this operator since kron(Amat,Bmat) is zero matrix
          ---------------------------------------------------------
          */
         }
      else {
         /*
          ------------------------------------------
          pair of non-zero Amat(k), Bmat(k) matrices
          ------------------------------------------
          */
         nC(ipatch,jpatch) = nC(ipatch,jpatch) + 1;
         };
     }; /* end for jpatch */
     }; /* end for ipatch */
     }; /* end for ioperator */

   if (idebug >= 1) {
           /*
            * ----------------------------------
            * count total number of IntegerTypeeractions
            * ----------------------------------
            */
           IntegerType total_number = 0;
           IntegerType ipatch = 0;
           IntegerType jpatch = 0;
           for(jpatch=1; jpatch <= npatches; jpatch++) {
           for(ipatch=1; ipatch <= npatches; ipatch++) {
                   total_number += nC(ipatch,jpatch);
           };
           };
           printf("setup_nC:npatches=%d,noperator=%d,total_number=%d\n",
                            npatches,   noperator,   total_number);

       };
}
