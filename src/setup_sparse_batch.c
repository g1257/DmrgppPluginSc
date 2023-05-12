#include <stdlib.h>
#include <assert.h>
#include "dmrg_types.h"
#include <math.h>

#include "dmrg_vbatch.h"
#include "dmrg_lapack.h"
#include "setup_sparse_batch.h"
#include "setup_nC.h"

#ifndef MIN
#define MIN(x,y)  (((x) < (y))?(x):(y))
#endif


#define index3(ipatch,jpatch,ioperator) \
   (  (  ((ipatch)-1) + (((jpatch)-1)*(npatches))  ) + \
         ( ((ioperator)-1)*((npatches)*(npatches)) )   )

#define gnnz_A(ipatch,jpatch,ioperator)  gnnz_A_[index3(ipatch,jpatch,ioperator)]

#define gnnz_B(ipatch,jpatch,ioperator) gnnz_B_[ index3(ipatch,jpatch,ioperator)]

void setup_sparse_batch( 
                   IntegerType noperator,
                   IntegerType npatches,

                   /*
                    ----------
                    IntegerTypeent(in)
                    ----------
                    */
                   IntegerType *left_patch_size_,
                   IntegerType *right_patch_size_,

                   FpType **Amatrix_, IntegerType *ld_Amatrix_,
                   FpType **Bmatrix_, IntegerType *ld_Bmatrix_,
                   

                   /*
                    -----------
                    IntegerTypeent(out)
                    -----------
                    */
                   IntegerType **pleft_patch_start,
                   IntegerType **pright_patch_start,
                   IntegerType **pxy_patch_start,

                   IntegerType **pnC,
                   FpType ***pgAbatch, IntegerType **pld_gAbatch,
                   FpType ***pgBbatch, IntegerType **pld_gBbatch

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
 returns the FpType *poIntegerTypeer to the Amat or Bmat matrices
 ---------------------------------------------------------
*/
#define Amatrix(ipatch,jpatch,ioperator) Amatrix_[  index3(ipatch,jpatch,ioperator) ]
#define Bmatrix(ipatch,jpatch,ioperator) Bmatrix_[  index3(ipatch,jpatch,ioperator) ]

#define ld_Amatrix(ipatch,jpatch,ioperator) ld_Amatrix_[  index3(ipatch,jpatch,ioperator) ]
#define ld_Bmatrix(ipatch,jpatch,ioperator) ld_Bmatrix_[  index3(ipatch,jpatch,ioperator) ]

{
  const IntegerType idebug = 1;
  const IntegerType ialign = 32;
  const IntegerType lfalse = 0;
  const IntegerType ltrue = !lfalse;
  const IntegerType use_Xlacpy = ltrue ;
  const double giga = 1000.0*1000.0*1000.0;

  double total_time = -dmrg_get_wtime();

  size_t nbytes_Abatch = 0;
  size_t nbytes_Bbatch = 0;

  IntegerType ipatch = 0;

  IntegerType gnnz_A_[npatches*npatches*noperator];
  IntegerType gnnz_B_[npatches*npatches*noperator];


  IntegerType left_sum_state = 0;
  IntegerType right_sum_state = 0;
  {
   IntegerType ipatch = 0;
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
     IntegerType nrowX = right_patch_size(ipatch);
     IntegerType ncolX = left_patch_size(ipatch);
     xy_patch_start(ipatch+1) = xy_patch_start(ipatch) + (nrowX*ncolX);
     };

    

  /*
     --------------------------------
     setup nC(1:npatches, 1:npatches)
     number of non-zero pairs of Amat(k), Bmat(k)
     in block (ipatch,jpatch)
     --------------------------------
   */
#define nC(i,j)  nC_[ indx2f(i,j,npatches)]
   IntegerType *nC_ = (IntegerType *) malloc(sizeof(IntegerType)*npatches*npatches);
   assert( nC_ != NULL );

   setup_nC( noperator, 
             npatches,
             Amatrix_, ld_Amatrix_,
             Bmatrix_, ld_Bmatrix_,
             left_patch_size_, 
             right_patch_size_,

             /*
              * ------------
              * IntegerTypeent(inout)
              * ------------
              */
             &(nC(1,1)),
             &(gnnz_A(1,1,1)),
             &(gnnz_B(1,1,1))
              );



  /*
   -------------------------------------------------- 
   setup storage for gAbatch{ipatch}, gBbatch{ipatch}
   -------------------------------------------------- 
   */
  IntegerType *ld_gAbatch_ = (IntegerType *) malloc(sizeof(IntegerType)*(npatches+1) );
  IntegerType *ld_gBbatch_ = (IntegerType *) malloc(sizeof(IntegerType)*(npatches+1) );
  assert( ld_gAbatch_ != NULL );
  assert( ld_gBbatch_ != NULL );
#define ld_gAbatch(ipatch) ld_gAbatch_[(ipatch)-1]
#define ld_gBbatch(ipatch) ld_gBbatch_[(ipatch)-1]

  {
  IntegerType ipatch = 0;
  for(ipatch=1; ipatch <= npatches; ipatch++) {
    IntegerType nrowA = left_patch_size(ipatch);
    IntegerType nrowB = right_patch_size(ipatch);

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

  IntegerType Abatch_sizes_[npatches];
  IntegerType Bbatch_sizes_[npatches];
#define Abatch_sizes(ipatch) Abatch_sizes_[(ipatch)-1]
#define Bbatch_sizes(ipatch) Bbatch_sizes_[(ipatch)-1]
  {
  IntegerType ipatch = 0;
  IntegerType jpatch = 0;

  for(ipatch=1; ipatch <= npatches; ipatch++) {
    Abatch_sizes(ipatch) = 0;
    Bbatch_sizes(ipatch) = 0;

    for(jpatch=1; jpatch <= npatches; jpatch++) {
       IntegerType nconnection = nC(ipatch,jpatch);
       if (nconnection >= 1) {
           /*
            ----------------------------
            accumulate number of columns
            ----------------------------
            */
           IntegerType ncolA = left_patch_size(jpatch);
           IntegerType ncolB = right_patch_size(jpatch);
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
//	 Abatch_sizes(ipatch) *= 2;
//     Bbatch_sizes(ipatch) *= 2;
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
  IntegerType ipatch = 0;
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

//  printf("sizeof(FbType)=%lf \n",double(sizeof(FpType)));

  assert( gAbatch_ != NULL );
  assert( gBbatch_ != NULL );

  nbytes_Abatch = sizeof(FpType) * sum_Abatch_sizes;
  nbytes_Bbatch = sizeof(FpType) * sum_Bbatch_sizes;
  FpType *pAmem = (FpType *) dmrg_malloc( nbytes_Abatch );
  FpType *pBmem = (FpType *) dmrg_malloc( nbytes_Bbatch );
  assert( pAmem != NULL );
  assert( pBmem != NULL );
  {
  IntegerType ipatch = 0;
  long ipA = 0;
  long ipB = 0;
  for(ipatch=1; ipatch <= npatches; ipatch++) {
     gAbatch(ipatch) = &(pAmem[ipA]);
	 ipA += Abatch_sizes(ipatch);
     gBbatch(ipatch) = &(pBmem[ipB]);
	 ipB += Bbatch_sizes(ipatch);
     };
  };

    

  



 /*
  -------------------------
  fill in Abatch and Bbatch
  -------------------------
  */

  {

   IntegerType ipatch = 0;
   IntegerType jpatch = 0;
   IntegerType ioperator = 0;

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
      
      IntegerType nrowA = left_patch_size(ipatch);
      IntegerType ncolA = left_patch_size(jpatch);

      IntegerType nrowB = right_patch_size(ipatch);
      IntegerType ncolB = right_patch_size(jpatch);

      IntegerType nnz_Amat = gnnz_A(ipatch,jpatch,ioperator);
      IntegerType nnz_Bmat = gnnz_B(ipatch,jpatch,ioperator);

      IntegerType has_work = (nnz_Amat >= 1) && (nnz_Bmat >= 1);
      if (has_work) {
        char uplo = ' ';
        IntegerType m = nrowA;
        IntegerType n = ncolA;
        IntegerType ld1 = ld_Amatrix(ipatch,jpatch,ioperator);
        IntegerType ld2 = ld_gAbatch(ipatch);

        IntegerType isok = (1 <= m) && (1 <= n) && (m <= ld1) && (m <= ld2);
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
        IntegerType m = nrowB;
        IntegerType n = ncolB;
        IntegerType ld1 = ld_Bmatrix(ipatch,jpatch,ioperator);
        IntegerType ld2 = ld_gBbatch(ipatch);
 
        IntegerType isok = (1 <= m) && (1 <= n) && (m <= ld1) && (m <= ld2);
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

#ifdef USE_MAGMA

   {
   IntegerType ngpu = dmrg_get_ngpu();
   size_t Abatch_inc = (sum_Abatch_sizes)/ngpu;
   size_t Bbatch_inc = (sum_Bbatch_sizes)/ngpu;
   size_t Abatch_inc_nbytes = sizeof(FpType) * Abatch_inc;
   size_t Bbatch_inc_nbytes = sizeof(FpType) * Bbatch_inc;

   IntegerType igpu = 0;
   for( igpu = 0; igpu < ngpu; igpu++) {
      size_t Aoffset = igpu * Abatch_inc;
      size_t Boffset = igpu * Bbatch_inc;
      FpType *pA = &( pAmem[Aoffset] );
      FpType *pB = &( pBmem[Boffset] );

      dmrg_set_readonly( (void *) pA, Abatch_inc_nbytes, igpu);
      dmrg_prefetch_to_device( (void *) pA, Abatch_inc_nbytes, igpu);

      dmrg_set_readonly( (void *) pB, Bbatch_inc_nbytes, igpu);
      dmrg_prefetch_to_device( (void *) pB, Bbatch_inc_nbytes, igpu);
      };
   };
#endif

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
          
                   


