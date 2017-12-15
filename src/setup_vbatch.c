#include <stdlib.h>
#include <assert.h>

#include "dmrg_vbatch.h"
#include "dmrg_lapack.h"
#include "setup_vbatch.h"

void setup_vbatch( int noperator,
                   int npatches,
                   int *left_patch_size_,
                   int *right_patch_size_,
                   int **pleft_patch_start,
                   int **pright_patch_start,
                   int **pxy_patch_start,
                   double **pAbatch, int *pld_Abatch,
                   double **pBbatch, int *pld_Bbatch,

                   double **Amatrix_, int *ld_Amatrix_,
                   double **Bmatrix_, int *ld_Bmatrix_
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
 returns the double *pointer to the Amat or Bmat matrices
 ---------------------------------------------------------
*/
#define Amatrix(ipatch,jpatch,ioperator) \
    Amatrix_[ ((jpatch)-1) + ((ipatch)-1)*(npatches) + \
              ((ioperator)-1)*((npatches)*(npatches)) ]
#define Bmatrix(ipatch,jpatch,ioperator) \
    Bmatrix_[ ((jpatch)-1) + ((ipatch)-1)*(npatches) + \
              ((ioperator)-1)*((npatches)*(npatches)) ]
#define ld_Amatrix(ipatch,jpatch,ioperator) \
    ld_Amatrix_[ ((jpatch)-1) + ((ipatch)-1)*(npatches) + \
              ((ioperator)-1)*((npatches)*(npatches)) ]
#define ld_Bmatrix(ipatch,jpatch,ioperator) \
    ld_Bmatrix_[ ((jpatch)-1) + ((ipatch)-1)*(npatches) + \
              ((ioperator)-1)*((npatches)*(npatches)) ]
{


  long left_max_state = 0;
  long right_max_state = 0;
  {
   int ipatch = 0;
   for(ipatch=1; ipatch <=  npatches; ipatch++) {
      left_max_state += left_patch_size(ipatch);
      right_max_state += right_patch_size(ipatch);
      };
  }

  int nrow_Abatch = left_max_state;
  int ncol_Abatch = left_max_state * noperator;

  int nrow_Bbatch = right_max_state;
  int ncol_Bbatch = right_max_state * noperator;

  const int ialign = 32;
  int ld_Abatch = ialign * ICEIL( nrow_Abatch, ialign );
  int ld_Bbatch = ialign * ICEIL( nrow_Bbatch, ialign );
  
  double *Abatch_ = (double *) dmrg_malloc( sizeof(double)*ld_Abatch * 
                                                           ncol_Abatch );
  double *Bbatch_ = (double *) dmrg_malloc( sizeof(double)*ld_Bbatch * 
                                                           ncol_Bbatch );
  assert( Abatch_ != 0 );
  assert( Bbatch_ != 0 );

  int ipatch = 0;
  long *left_patch_start_ = (long *) malloc(sizeof(long)*(npatches+1));
  long *right_patch_start_ = (long *) malloc(sizeof(long)*(npatches+1));
  long *xy_patch_start_ = (long *) malloc(sizeof(long)*(npatches+1));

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
   ---------------------------
   set seed to be reproducible
   ---------------------------
   */
  {
  unsigned int iseed = 13;
  srand(  iseed );
  }

 /*
  -------------------------
  fill in Abatch and Bbatch
  -------------------------
  */
  {
  const size_t size_Abatch = ((size_t) ld_Abatch) * left_max_state * noperator;
  const size_t size_Bbatch = ((size_t) ld_Bbatch) * right_max_state * noperator;


  {
#ifdef USE_GETSET
  double *hAbatch_ = (double *) malloc( sizeof(double) * size_Abatch );
#else
  double *hAbatch_ = Abatch_;
#endif

   int ipatch = 0;
   int jpatch = 0;
   int ioperator = 0;

   for(ioperator=1; ioperator <= noperator; ioperator++) {
   for(jpatch=1; jpatch <= npatches; jpatch++) {
   for(ipatch=1; ipatch <= npataches; ipatch++) {
      double *Asrc = Amatrix(ipatch,jpatch,ioperator);
      int ld_Asrc = ld_Amatrix(ipatch,jpatch,ioperator);
      int nrow_Asrc = left_patch_size(ipatch);
      int ncol_Asrc = left_patch_size(jpatch);

      int ia = left_patch_start(ipatch);
      int ja = left_patch_start(jpatch);
      
      double *Adest = &(hAbatch(ia, ja + (ioperator-1)*left_max_state));
      int ld_Adest = ld_Abatch;

      {
      char uplo = ' ';
      dlacpy_(  &uplo, &nrow_Asrc, &ncol_Asrc, 
                       Asrc, &ld_Asrc, 
                       Adest, &ld_Adest);
      };
     };
     };
     };



#ifdef USE_GETSET
    {
    const int incx = 1;
    const int incy = 1;
    dmrg_dsetvector( size_Abatch, 
                     &(hAbatch_[0]), incx, 
                     Abatch_,        incy );

    }
    free( hAbatch_ );
#endif

  };





  {
#ifdef USE_GETSET
  double *hBbatch_ = (double *) malloc( sizeof(double) * size_Bbatch );
  assert( hBbatch_ != NULL );
#else
  double *hBbatch_ = Bbatch_;
#endif

   for(ioperator=1; ioperator <= noperator; ioperator++) {
   for(jpatch=1; jpatch <= npatches; jpatch++) {
   for(ipatch=1; ipatch <= npataches; ipatch++) {

     double *Bsrc = Bmatrix(ipatch,jpatch,ioperator);
     int ld_Bsrc = ld_Bmatrix(ipatch,jpatch,ioperator);
     int nrow_Bsrc = right_patch_size(ipatch);
     int ncol_Bsrc = right_patch_size(jpatch);

     int ib = right_patch_start(ipatch);
     int jb = right_patch_start(jpatch);

     double *Bdest = &( hBbatch(ib,jb + (ioperator-1)*right_max_state));
     int ld_Bdest = ld_Bbatch;

     {
     char uplo = ' ';
     dlacpy_( &uplo, &nrow_Bsrc, &ncol_Bsrc, 
                     Bsrc, &ld_Bsrc, 
                     Bdest, &ld_Bdest );
     };

     
    };
    };
    };

#ifdef USE_GETSET
    {
    const int incx = 1;
    const int incy = 1;
    dmrg_dsetvector(size_Bbatch, 
                    &(hBbatch_[0]), incx, 
                    Bbatch_,        incy );
    };

   free( hBbatch_ );
#endif

  };
  
 }


  



  *pAbatch = Abatch_;
  *pBbatch = Bbatch_;
  *pleft_patch_start = left_patch_start_;
  *pright_patch_start = right_patch_start_;
  *pxy_patch_start = xy_patch_start_;

  *pld_Abatch = ld_Abatch;
  *pld_Bbatch = ld_Bbatch;
}
          
                   
