#include <stdlib.h>
#include <assert.h>
#include <inttypes.h>
#include <math.h>


#include "dmrg_vbatch.h"
#include "dmrg_lapack.h"
#include "setup_sparse_batch.h"

#ifndef MIN
#define MIN(x,y)  (((x) < (y))?(x):(y))
#endif


#define index3(ipatch,jpatch,ioperator) \
   (  (  ((ipatch)-1) + (((jpatch)-1)*(npatches))  ) + \
         ( ((ioperator)-1)*((npatches)*(npatches)) )   )

#define gnnz_A(ipatch,jpatch,ioperator)  gnnz_A_[index3(ipatch,jpatch,ioperator)]

#define gnnz_B(ipatch,jpatch,ioperator) gnnz_B_[ index3(ipatch,jpatch,ioperator)]




void setup_sparse_batch( 
                   int noperator,
                   int npatches,

                   /*
                    ----------
                    intent(in)
                    ----------
                    */
                   int *left_patch_size_,
                   int *right_patch_size_,

                   FpType **Amatrix_, int *ld_Amatrix_,
                   FpType **Bmatrix_, int *ld_Bmatrix_,
                   

                   /*
                    -----------
                    intent(out)
                    -----------
                    */
                   IntegerType **pleft_patch_start,
                   IntegerType **pright_patch_start,
                   IntegerType **pxy_patch_start,

                   IntegerType **pnC,
                   FpType ***pgAbatch, int **pld_gAbatch,
                   FpType ***pgBbatch, int **pld_gBbatch

                    )
#define left_patch_size(ipatch) left_patch_size_[ (ipatch)-1]
#define right_patch_size(ipatch) right_patch_size_[ (ipatch)-1]
#define left_patch_start(ipatch) left_patch_start_[ (ipatch)-1]
#define right_patch_start(ipatch) right_patch_start_[ (ipatch)-1]
#define xy_patch_start(ipatch) xy_patch_start_[ (ipatch)-1]

#define hAbatch(i,j)  hAbatch_[indx2f(i,j,ld_Abatch)]
#define hBbatch(i,j)  hBbatch_[indx2f(i,j,ld_Bbatch)]

/*
 ---------------------------------------------------------
 returns the FpType *pointer to the Amat or Bmat matrices
 ---------------------------------------------------------
*/
#define Amatrix(ipatch,jpatch,ioperator) Amatrix_[  index3(ipatch,jpatch,ioperator) ]
#define Bmatrix(ipatch,jpatch,ioperator) Bmatrix_[  index3(ipatch,jpatch,ioperator) ]

#define ld_Amatrix(ipatch,jpatch,ioperator) ld_Amatrix_[  index3(ipatch,jpatch,ioperator) ]
#define ld_Bmatrix(ipatch,jpatch,ioperator) ld_Bmatrix_[  index3(ipatch,jpatch,ioperator) ]

{
  const int idebug = 1;
  const int ialign = 32;
  const int false = 0;
  const int true = !false;
  const int use_Xlacpy = true ;
  const double giga = 1000.0*1000.0*1000.0;

  double total_time = -dmrg_get_wtime();

  size_t nbytes_Abatch = 0;
  size_t nbytes_Bbatch = 0;

  int ipatch = 0;

  int gnnz_A_[npatches*npatches*noperator];
  int gnnz_B_[npatches*npatches*noperator];


  int left_sum_state = 0;
  int right_sum_state = 0;
  {
   int ipatch = 0;
   for(ipatch=1; ipatch <=  npatches; ipatch++) {
      left_sum_state += left_patch_size(ipatch);
      right_sum_state += right_patch_size(ipatch);

      assert( left_patch_size(ipatch) >= 1);
      assert( right_patch_size(ipatch) >= 1);
      };

   assert( left_sum_state >= 1);
   assert( right_sum_state >= 1);
  }
  if (idebug >= 1) {
     printf("setup_sparse_batch:npatches=%d,noperator=%d,",
                                npatches,   noperator );
     printf("left_sum_state=%d,right_sum_state=%d\n",
             left_sum_state,   right_sum_state );
     };


  IntegerType *left_patch_start_ = (IntegerType *) malloc(sizeof(IntegerType)*(npatches+1));
  IntegerType *right_patch_start_ = (IntegerType *) malloc(sizeof(IntegerType)*(npatches+1));
  IntegerType *xy_patch_start_ = (IntegerType *) malloc(sizeof(IntegerType)*(npatches+1));

  assert( left_patch_start_ != NULL );
  assert( right_patch_start_ != NULL );
  assert( xy_patch_start_ != NULL );

  left_patch_start(1) = 1;
  for(ipatch=1; ipatch <= npatches; ipatch++) {
    left_patch_start(ipatch+1) = left_patch_start(ipatch) + left_patch_size(ipatch);
    };

  right_patch_start(1) = 1;
  for(ipatch=1; ipatch <= npatches; ipatch++) {
    right_patch_start(ipatch+1) = right_patch_start(ipatch) + right_patch_size(ipatch);
    };
    
  xy_patch_start(1) = 1;
  for(ipatch=1; ipatch <= npatches; ipatch++) {
     int nrowX = right_patch_size(ipatch);
     int ncolX = left_patch_size(ipatch);
     xy_patch_start(ipatch+1) = xy_patch_start(ipatch) + (nrowX*ncolX);
     };

    

  /*
     --------------------------------
     setup nC(1:npatches, 1:npatches)
     number of non-zero pairs of Amat(k), Bmat(k)
     in block (ipatch,jpatch)
     --------------------------------
   */
   IntegerType *nC_ = (IntegerType *) malloc( sizeof(IntegerType) * npatches * npatches );
   assert( nC_ != NULL );
#define nC(i,j)  nC_[ indx2f(i,j,npatches)]
   {
   int ipatch = 0;
   int jpatch = 0;
   int ioperator = 0;

   for(jpatch=1; jpatch <= npatches; jpatch++) {
   for(ipatch=1; ipatch <= npatches; ipatch++) {
     nC(ipatch,jpatch) = 0;
     };
     };



   for(ioperator=1; ioperator <= noperator; ioperator++) {
   for(jpatch=1; jpatch <= npatches; jpatch++) {
   for(ipatch=1; ipatch <= npatches; ipatch++) {
      FpType *Amat_ = Amatrix(ipatch,jpatch,ioperator);
      FpType *Bmat_ = Bmatrix(ipatch,jpatch,ioperator);
      int ld_Amat = ld_Amatrix(ipatch,jpatch,ioperator);
      int ld_Bmat = ld_Bmatrix(ipatch,jpatch,ioperator);
#define Amat(i,j)  Amat_[indx2f(i,j,ld_Amat)]
#define Bmat(i,j)  Bmat_[indx2f(i,j,ld_Bmat)]

      int nrowA = left_patch_size(ipatch);
      int ncolA = left_patch_size(jpatch);
 
      int nrowB = right_patch_size(ipatch);
      int ncolB = right_patch_size(jpatch);
      
      int nnz_Amat = 0;
      int nnz_Bmat = 0;

      /*
       --------------------------------------------------------------
       Note: treat a NULL pointer as pointer to a matrix of all zeros
       --------------------------------------------------------------
       */
      if (Amat_ == NULL) {
          nnz_Amat = 0;
          }
      else {
          int ia = 0;
          int ja = 0;
          for(ja=1; ja <= ncolA; ja++) {
          for(ia=1; ia <= nrowA; ia++) {
               nnz_Amat = (Amat(ia,ja) == 0)? nnz_Amat : (nnz_Amat + 1);
               };
               };
          };
 
      if (Bmat_ == NULL) {
         nnz_Bmat = 0;
         }
      else {
         int ib = 0;
         int jb = 0;
         for(jb=1; jb <= ncolB; jb++) {
         for(ib=1; ib <= nrowB; ib++) {
             nnz_Bmat = (Bmat(ib,jb) == 0) ? nnz_Bmat : (nnz_Bmat + 1);
             };
             };
          };
      gnnz_A(ipatch,jpatch,ioperator) = nnz_Amat;
      gnnz_B(ipatch,jpatch,ioperator) = nnz_Bmat;

      int is_zero_Amat = (nnz_Amat == 0);
      int is_zero_Bmat = (nnz_Bmat == 0);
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

   };

  /*
   -------------------------------------------------- 
   setup storage for gAbatch{ipatch}, gBbatch{ipatch}
   -------------------------------------------------- 
   */
  IntegerType *ld_gAbatch_ = (IntegerType *) malloc( sizeof(IntegerType) * npatches );
  IntegerType *ld_gBbatch_ = (IntegerType *) malloc( sizeof(IntegerType) * npatches );
  assert( ld_gAbatch_ != NULL );
  assert( ld_gBbatch_ != NULL );
#define ld_gAbatch(ipatch) ld_gAbatch_[(ipatch)-1]
#define ld_gBbatch(ipatch) ld_gBbatch_[(ipatch)-1]

  {
  int ipatch = 0;
  for(ipatch=1; ipatch <= npatches; ipatch++) {
    int nrowA = left_patch_size(ipatch);
    int nrowB = right_patch_size(ipatch);

    ld_gAbatch(ipatch) = ialign * ICEIL( nrowA, ialign);
    ld_gBbatch(ipatch) = ialign * ICEIL( nrowB, ialign);

    assert( (1 <= nrowA) && (nrowA <= ld_gAbatch(ipatch)) );
    assert( (1 <= nrowB) && (nrowB <= ld_gBbatch(ipatch)) );
    };
  };


  /*
   --------------------------------------------
   calculate the amount of storage needed per
   block row  gAbatch{ipatch},  gBbatch{ipatch}
   --------------------------------------------
  */

  int Abatch_sizes_[npatches];
  int Bbatch_sizes_[npatches];
#define Abatch_sizes(ipatch) Abatch_sizes_[(ipatch)-1]
#define Bbatch_sizes(ipatch) Bbatch_sizes_[(ipatch)-1]
  {
  int ipatch = 0;
  int jpatch = 0;

  for(ipatch=1; ipatch <= npatches; ipatch++) {
    Abatch_sizes(ipatch) = 0;
    Bbatch_sizes(ipatch) = 0;

    for(jpatch=1; jpatch <= npatches; jpatch++) {
       int nconnection = nC(ipatch,jpatch);
       if (nconnection >= 1) {
           /*
            ----------------------------
            accumulate number of columns
            ----------------------------
            */
           int ncolA = left_patch_size(jpatch);
           int ncolB = right_patch_size(jpatch);
           Abatch_sizes(ipatch) +=  (nconnection * ncolA);
           Bbatch_sizes(ipatch) +=  (nconnection * ncolB);
           };
        };
     /*
      -----------------------
      total number of entries
      -----------------------
      */
     Abatch_sizes(ipatch) *= ld_gAbatch(ipatch);
     Bbatch_sizes(ipatch) *= ld_gBbatch(ipatch);
    }; /* end for ipatch */

  };

  /*
   ------------------------------
   calculate total storage needed
   ------------------------------
   */
  long sum_Abatch_sizes = 0;
  long sum_Bbatch_sizes = 0;
  {
  int ipatch = 0;
  for(ipatch=1; ipatch <= npatches; ipatch++) {
     sum_Abatch_sizes += Abatch_sizes(ipatch);
     sum_Bbatch_sizes += Bbatch_sizes(ipatch);
     };
  };
 /*
  -----------------------------------
  allocate storage for Abatch, Bbatch 
  Each Abatch{ipatch} is a contiguous block of memory
  Each Bbatch{ipatch} is a contiguous block of memory
  
  Moreover, all from a very large contiguous block of memory
  -----------------------------------
  */

#define gAbatch(ipatch) gAbatch_[(ipatch)-1]
#define gBbatch(ipatch) gBbatch_[(ipatch)-1]

  FpType ** gAbatch_ = (FpType **) malloc( sizeof(FpType *) * npatches );
  FpType ** gBbatch_ = (FpType **) malloc( sizeof(FpType *) * npatches );

  assert( gAbatch_ != NULL );
  assert( gBbatch_ != NULL );

  nbytes_Abatch = sizeof(FpType) * sum_Abatch_sizes;
  nbytes_Bbatch = sizeof(FpType) * sum_Bbatch_sizes;
  FpType *pAmem = (FpType *) dmrg_malloc( nbytes_Abatch );
  FpType *pBmem = (FpType *) dmrg_malloc( nbytes_Bbatch );
  assert( pAmem != NULL );
  assert( pBmem != NULL );
  {
  int ipatch = 0;
  long ipA = 0;
  long ipB = 0;
  for(ipatch=1; ipatch <= npatches; ipatch++) {
     gAbatch(ipatch) = &(pAmem[ipA]);  ipA += Abatch_sizes(ipatch);
     gBbatch(ipatch) = &(pBmem[ipB]);  ipB += Bbatch_sizes(ipatch);
     };
  };

    

  



 /*
  -------------------------
  fill in Abatch and Bbatch
  -------------------------
  */

  {

   int ipatch = 0;
   int jpatch = 0;
   int ioperator = 0;

   /*
    --------------------------------
    Note the order of loops is important:

    for ipatch is  outer most loop
    for ioperator is inner most loop
    --------------------------------
    
    */

   for(ipatch=1; ipatch <= npatches; ipatch++) {
    FpType *Adest = gAbatch(ipatch);
    FpType *Bdest = gBbatch(ipatch);

   for(jpatch=1; jpatch <= npatches; jpatch++) {
   for(ioperator=1; ioperator <= noperator; ioperator++) {
      FpType *Asrc = Amatrix(ipatch,jpatch,ioperator);
      FpType *Bsrc = Bmatrix(ipatch,jpatch,ioperator);
      
      int nrowA = left_patch_size(ipatch);
      int ncolA = left_patch_size(jpatch);

      int nrowB = right_patch_size(ipatch);
      int ncolB = right_patch_size(jpatch);

      int nnz_Amat = gnnz_A(ipatch,jpatch,ioperator);
      int nnz_Bmat = gnnz_B(ipatch,jpatch,ioperator);

      int has_work = (nnz_Amat >= 1) && (nnz_Bmat >= 1);
      if (has_work) {
        char uplo = ' ';
        int m = nrowA;
        int n = ncolA;
        int ld1 = ld_Amatrix(ipatch,jpatch,ioperator);
        int ld2 = ld_gAbatch(ipatch);

        int isok = (1 <= m) && (1 <= n) && (m <= ld1) && (m <= ld2);
        assert( isok );


        if (use_Xlacpy) {
           Xlacpy_(  &uplo, &m, &n, Asrc, &ld1, Adest, &ld2);
           }
        else {
           dmrg_lacpy( uplo, m,n,  Asrc,ld1, Adest, ld2 );
           };
        
        Adest += (ld2 * n);
        };

      if (has_work) {
        char uplo = ' ';
        int m = nrowB;
        int n = ncolB;
        int ld1 = ld_Bmatrix(ipatch,jpatch,ioperator);
        int ld2 = ld_gBbatch(ipatch);
 
        int isok = (1 <= m) && (1 <= n) && (m <= ld1) && (m <= ld2);
        assert(isok);

        if (use_Xlacpy) {
           Xlacpy_(  &uplo, &m, &n, Bsrc, &ld1, Bdest, &ld2);
           }
        else {
           dmrg_lacpy( uplo, m,n, Bsrc, ld1, Bdest, ld2 );
        };

        Bdest += (ld2 * n);


      };
     }; /* end for ioperator */
     }; /* end for jpatch */

   }; /* end for ipatch */

   dmrg_prefetch_to_device( pAmem, sum_Abatch_sizes);
   dmrg_prefetch_to_device( pBmem, sum_Bbatch_sizes);

  };





  *pleft_patch_start = left_patch_start_;
  *pright_patch_start = right_patch_start_;
  *pxy_patch_start = xy_patch_start_;

  *pnC = nC_;
  *pgAbatch = gAbatch_;
  *pgBbatch = gBbatch_;
  *pld_gAbatch = ld_gAbatch_;
  *pld_gBbatch = ld_gBbatch_;

  total_time += dmrg_get_wtime();
  if (idebug >= 1) {
          printf("setup_sparse_batch: total_time = %lf \n", 
                                      total_time );
          printf("setup_sparse_batch:memory Abatch (%lf GBytes) Bbatch (%lf GBytes)\n",
                 (double) nbytes_Abatch/(giga),
                 (double) nbytes_Bbatch/(giga) );

  };
}
          
                   


