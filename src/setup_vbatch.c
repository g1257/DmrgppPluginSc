#include <stdlib.h>
#include <assert.h>
#include "dmrg_types.h"
#include <math.h>
#include <complex.h>


#include "dmrg_vbatch.h"
#include "dmrg_lapack.h"
#include "setup_vbatch.h"


static IntegerType icall = 0;
static
void print_nnz( IntegerType noperator, IntegerType npatches, IntegerType ncall, 
                IntegerType left_patch_size_[], IntegerType right_patch_size_[],
                IntegerType gnnz_A_[], IntegerType gnnz_B_[] )
{
 IntegerType const MAX_STRLEN = 2*1024;

 char filename_A[MAX_STRLEN+1];
 char filename_B[MAX_STRLEN+1];

 snprintf( &(filename_A[0]), MAX_STRLEN, "Abatch.%05d.m",ncall );
 snprintf( &(filename_B[0]), MAX_STRLEN, "Bbatch.%05d.m",ncall );

 FILE *fid_A = fopen( filename_A, "w");
 FILE *fid_B = fopen( filename_B, "w");

 assert( fid_A != NULL );
 assert( fid_B != NULL );

 IntegerType ipatch = 0;
 IntegerType jpatch = 0;
 IntegerType ioperator = 0;

 fprintf(fid_A,"left_patch_size = zeros(%d,1);\n", npatches);
 fprintf(fid_B,"right_patch_size = zeros(%d,1);\n", npatches);

 for(ipatch=1; ipatch <= npatches; ipatch++) {
    fprintf(fid_A,"left_patch_size(%d) = %d;\n", ipatch,left_patch_size_[(ipatch)-1]);
    fprintf(fid_B,"right_patch_size(%d) = %d;\n", ipatch,right_patch_size_[(ipatch)-1]);
    };
    
 

 fprintf(fid_A,"gnnz_A = zeros([%d,%d,%d]);\n", npatches,npatches,noperator);
 fprintf(fid_B,"gnnz_B = zeros([%d,%d,%d]);\n", npatches,npatches,noperator);

 for(ioperator=1; ioperator <= noperator; ioperator++) {
   for(jpatch=1; jpatch <= npatches; jpatch++) {
     for(ipatch=1; ipatch <= npatches; ipatch++) {
       if (gnnz_A_[index3(ipatch,jpatch,ioperator,npatches)] > 0) {
         fprintf( fid_A,"gnnz_A(%d,%d,%d) = %d;\n", 
                  ipatch,jpatch,ioperator,gnnz_A_[index3(ipatch,jpatch,ioperator,npatches)]);
         };

       if (gnnz_B_[index3(ipatch,jpatch,ioperator,npatches)] > 0) {
         fprintf( fid_B,"gnnz_B(%d,%d,%d) = %d;\n", 
                  ipatch,jpatch,ioperator,gnnz_B_[index3(ipatch,jpatch,ioperator,npatches)]);
         };
       };
     };
   };



 IntegerType istat_A = fclose( fid_A );
 IntegerType istat_B = fclose( fid_B );

 assert( istat_A == 0);
 assert( istat_B == 0);
 
}



void setup_vbatch( IntegerType noperator,
                   IntegerType npatches,
                   IntegerType *left_patch_size_,
                   IntegerType *right_patch_size_,

                   IntegerType **pleft_patch_start,
                   IntegerType **pright_patch_start,
                   IntegerType **pxy_patch_start,

                   FpType **pAbatch, IntegerType *pld_Abatch,

                   FpType **pBbatch, IntegerType *pld_Bbatch,

                   FpType **Amatrix_, IntegerType *ld_Amatrix_,
                   FpType **Bmatrix_, IntegerType *ld_Bmatrix_
                    )
/*
 ---------------------------------------------------------
 returns the FpType *pointer to the Amat or Bmat matrices
 ---------------------------------------------------------
*/

{
  const IntegerType idebug = 2;

  const double giga = 1000.0*1000.0*1000.0;
  size_t nbytes_Abatch = 0;
  size_t nbytes_Bbatch = 0;

  double nnz_A[noperator];
  double nnz_B[noperator]; 
  double nnz_Adiag[noperator];
  double nnz_Bdiag[noperator];
  IntegerType gnnz_A_[npatches*npatches*noperator];
  IntegerType gnnz_B_[npatches*npatches*noperator];


  if (idebug >= 1) {
    IntegerType i = 0;
    for(i=0; i < noperator; i++) {
         nnz_A[i] = 0;
         nnz_B[i] = 0;
         nnz_Adiag[i] = 0;
         nnz_Bdiag[i] = 0;
         };
    };

  IntegerType left_max_state = 0;
  IntegerType right_max_state = 0;
  {
   IntegerType ipatch = 0;
   for(ipatch=1; ipatch <=  npatches; ipatch++) {
      left_max_state += left_patch_size_[(ipatch)-1];
      right_max_state += right_patch_size_[(ipatch)-1];

      assert( left_patch_size_[(ipatch)-1] >= 1);
      assert( right_patch_size_[(ipatch)-1] >= 1);
      };
  }

  IntegerType nrow_Abatch = left_max_state;
  IntegerType ncol_Abatch = left_max_state * noperator;

  IntegerType nrow_Bbatch = right_max_state;
  IntegerType ncol_Bbatch = right_max_state * noperator;

  const IntegerType ialign = 32;
  IntegerType ld_Abatch = ialign * ICEIL( nrow_Abatch, ialign );
  IntegerType ld_Bbatch = ialign * ICEIL( nrow_Bbatch, ialign );
  
  nbytes_Abatch = ( sizeof(FpType)*ld_Abatch * ncol_Abatch );
  nbytes_Bbatch = ( sizeof(FpType)*ld_Bbatch * ncol_Bbatch );

  FpType *Abatch_ = new FpType[ld_Abatch * ncol_Abatch];
  FpType *Bbatch_ = new FpType[ld_Bbatch * ncol_Bbatch];
  
  assert( Abatch_ != 0 );
  assert( Bbatch_ != 0 );

  IntegerType ipatch = 0;
  IntegerType *left_patch_start_ = new IntegerType[npatches+1];
  IntegerType *right_patch_start_ = new IntegerType[npatches+1];
  IntegerType *xy_patch_start_ = new IntegerType[npatches+1]; 
  assert( left_patch_start_ != NULL );
  assert( right_patch_start_ != NULL );
  assert( xy_patch_start_ != NULL );

  left_patch_start_[0] = 1;
  for(ipatch=1; ipatch <= npatches; ipatch++) {
    left_patch_start_[ipatch] = left_patch_start_[(ipatch)-1] + left_patch_size_[(ipatch)-1];
    };

  right_patch_start_[0] = 1;
  for(ipatch=1; ipatch <= npatches; ipatch++) {
    right_patch_start_[ipatch] = right_patch_start_[(ipatch)-1] + right_patch_size_[(ipatch)-1];
    };
    
  xy_patch_start_[0] = 1;
  for(ipatch=1; ipatch <= npatches; ipatch++) {
     IntegerType nrowX = right_patch_size_[(ipatch)-1];
     IntegerType ncolX = left_patch_size_[(ipatch)-1];
     xy_patch_start_[ipatch] = xy_patch_start_[(ipatch)-1] + (nrowX*ncolX);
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

  assert( size_Abatch >= 1 );
  assert( size_Bbatch >= 1 );

  {
#ifdef USE_GETSET
  FpType *hAbatch_ = new FpType[size_Abatch];
#else
  FpType *hAbatch_ = Abatch_;
#endif

   IntegerType ipatch = 0;
   IntegerType jpatch = 0;
   IntegerType ioperator = 0;

   for(ioperator=1; ioperator <= noperator; ioperator++) {
   for(jpatch=1; jpatch <= npatches; jpatch++) {
   for(ipatch=1; ipatch <= npatches; ipatch++) {
      FpType *Asrc = Amatrix_[index3(ipatch,jpatch,ioperator,npatches)];
      IntegerType ld_Asrc = ld_Amatrix_[index3(ipatch,jpatch,ioperator,npatches)];
      IntegerType nrow_Asrc = left_patch_size_[(ipatch)-1];
      IntegerType ncol_Asrc = left_patch_size_[(jpatch)-1];

      IntegerType ia = left_patch_start_[(ipatch)-1];
      IntegerType ja = left_patch_start_[(jpatch)-1];
      
      FpType *Adest = &(hAbatch_[indx2f(ia,ja + (ioperator-1)*left_max_state,ld_Abatch)]); 
      IntegerType ld_Adest = ld_Abatch;

      {
      char uplo = ' ';
      IntegerType m = nrow_Asrc;
      IntegerType n = ncol_Asrc;
      IntegerType ld1 = ld_Asrc;
      IntegerType ld2 = ld_Adest;

      IntegerType isok = (1 <= m) &&
                 (1 <= n) &&
                 (m <= ld1) &&
                 (m <= ld2);
      if (!isok) {
       printf("setup_vbatch:ipatch=%d,jpatch=%d,ioperator=%d\n",
                            ipatch, jpatch, ioperator );
       printf("npatches=%d,noperator=%d, left_max_state=%d\n",
               (IntegerType) npatches, (IntegerType) noperator,(IntegerType) left_max_state );
       printf("m=%d,n=%d,ld1=%d,ld2=%d\n", 
               m, n, ld1, ld2 );
       printf("ia=%d, ja=%d\n", ia, ja );
       };
           

      assert( m >= 1);
      assert( n >= 1);
      assert( m <= ld1 );
      assert( m <= ld2 );

      //  ------------------------------------------
      //  copy m by n submatrix from Asrc  to Adest
      //  ------------------------------------------

      Xlacpy_(  &uplo, &m, &n, 
                       Asrc, &ld1, 
                       Adest, &ld2);


      if (idebug >= 1) {
        IntegerType i = 0;
        IntegerType j = 0;
        double lnnz_A = 0;
        const double tiny = 1.0/pow(2,50);
        for(j=0; j < n; j++) {
        for(i=0; i < m; i++) {
           double abs_aij = ABS(  Asrc[i+j*ld1] );
           lnnz_A += (abs_aij <  tiny ) ? 0 : 1;
           };
           };
        nnz_A[ioperator-1] += lnnz_A;

        if (ipatch == jpatch) {
           nnz_Adiag[ioperator-1] += lnnz_A;
           };

        gnnz_A_[index3(ipatch,jpatch,ioperator,npatches)] = lnnz_A;
        };


      };
     };
     };
     };



#ifdef USE_GETSET
    {
    const IntegerType incx = 1;
    const IntegerType incy = 1;

    IntegerType n = size_Abatch;
    IntegerType istart = 1;
    const IntegerType nb = 1024*1024*1024;
  
    for(istart=1; istart <= n;  istart += nb) {
       IntegerType iend = MIN( n, istart+nb-1);
       IntegerType isize = (iend - istart + 1);
       FpType *src  = &(hAbatch_[istart-1]);
       FpType *dest = &(Abatch_[istart-1]);

       dmrg_Xsetvector( isize, 
                        src,         incx, 
                        dest,        incy );
       };

    }
    delete[] hAbatch_;
#endif

  };





  {
#ifdef USE_GETSET

    FpType *hBbatch_ = new FpType[size_Bbatch];
#else
  FpType *hBbatch_ = Bbatch_;
#endif

   IntegerType ioperator = 0;
   for(ioperator=1; ioperator <= noperator; ioperator++) {
     IntegerType jpatch = 0;
     for(jpatch=1; jpatch <= npatches; jpatch++) {
       IntegerType ipatch = 0;
       for(ipatch=1; ipatch <= npatches; ipatch++) {

       FpType *Bsrc = Bmatrix_[index3(ipatch,jpatch,ioperator,npatches)];
       IntegerType ld_Bsrc = ld_Bmatrix_[index3(ipatch,jpatch,ioperator,npatches)];
       IntegerType nrow_Bsrc = right_patch_size_[(ipatch)-1];
       IntegerType ncol_Bsrc = right_patch_size_[(jpatch)-1];
  
       IntegerType ib = right_patch_start_[(ipatch)-1];
       IntegerType jb = right_patch_start_[(jpatch)-1];
  
       FpType *Bdest = &( hBbatch_[indx2f(ib,jb + (ioperator-1)*right_max_state,ld_Bbatch)]);
       IntegerType ld_Bdest = ld_Bbatch;
  
       {
       char uplo = ' ';
       IntegerType m = nrow_Bsrc;
       IntegerType n = ncol_Bsrc;
       IntegerType ld1 = ld_Bsrc;
       IntegerType ld2 = ld_Bdest;

       assert( 1 <= m );
       assert( 1 <= n );
       assert( m <= ld1 );
       assert( m <= ld2 );
  
       Xlacpy_( &uplo, &m, &n, 
                       Bsrc, &ld1, 
                       Bdest, &ld2 );


       if (idebug >= 1) {
          IntegerType i = 0;
          IntegerType j = 0;
          double lnnz_B = 0;
          const double tiny = 1.0/pow(2.0,50);
          for(j=0; j < n; j++) {
          for(i=0; i < m; i++) {
             double abs_bij = ABS( Bsrc[i+j*ld1] );
             lnnz_B += (abs_bij < tiny) ? 0 : 1 ;
             };
             };
          nnz_B[ioperator-1] += lnnz_B;
          if (ipatch == jpatch) {
              nnz_Bdiag[ioperator-1] += lnnz_B;
              };
          gnnz_B_[index3(ipatch,jpatch,ioperator,npatches)] = lnnz_B;
          };

 
       };
  
       
      };
      };
    };

#ifdef USE_GETSET
    {
    const IntegerType incx = 1;
    const IntegerType incy = 1;

    IntegerType n = size_Bbatch;
    IntegerType istart = 0;
    const IntegerType nb = 1024*1024*1024;

    for( istart=1; istart <= n; istart += nb ) {
      IntegerType iend = MIN(n, istart+nb-1);
      IntegerType isize = (iend - istart + 1);
      FpType *src = &(hBbatch_[ istart-1 ]);
      FpType *dest = &(Bbatch_[ istart-1]);

      dmrg_Xsetvector(isize, 
                    src,         incx, 
                    dest,        incy );
      };
    };

   delete[] hBbatch_;
#endif

  };
  
 }


  if (idebug >= 1) {
  /*
   * ------------- 
   * estimate work for Y = B * X * transpose(A);
   * ------------- 
   */
     
     double total_flops_method_1 = 0;
     double total_flops_method_2 = 0;
     double total_flops_min = 0;


     IntegerType ipatch = 0;
     IntegerType jpatch = 0;

     long left_sum = 0;
     long right_sum = 0;
     for(ipatch=1; ipatch <= npatches; ipatch++) {
           IntegerType left_size = left_patch_size_[(ipatch)-1];
           IntegerType right_size = right_patch_size_[(ipatch)-1];
          
           left_sum += left_size;
           right_sum += right_size;

           assert( 1 <= left_size );
           assert( 1 <= right_size );
           };
      assert( left_sum == left_max_state );
      assert( right_sum == right_max_state );
       


     for( jpatch=1; jpatch <= npatches; jpatch++) {
     for( ipatch=1; ipatch <= npatches; ipatch++) {

          
          IntegerType nrowA = left_patch_size_[(ipatch)-1];
          IntegerType ncolA = left_patch_size_[(jpatch)-1];
          IntegerType nrowB = right_patch_size_[(ipatch)-1];
          IntegerType ncolB = right_patch_size_[(jpatch)-1];

          IntegerType nrowX = ncolB;
          IntegerType ncolX = ncolA;
          IntegerType nrowY = nrowB;
          IntegerType ncolY = nrowA;

          IntegerType nrowBX = nrowB;
          IntegerType ncolBX = ncolX;
          

          /*
           ---------------------------------------------------------
           Method 1:  (i) BX = B * X,    (ii)  Y = BX * transpose(A)
           ---------------------------------------------------------
           */
          double flops_bx =   (2.0*(nrowBX * ncolBX)) * ncolB;
          double flops_bx_a = (2.0*(nrowY * ncolY)) * ncolBX;
          double flops_method_1 = flops_bx + flops_bx_a;

          /*
           ---------------------------------------------------------
           Method 2:  (i) XAt = X * transpose(A),    (ii)  Y = B * XAt
           ---------------------------------------------------------
           */
          double flops_xat = (2.0*(nrowX * nrowA))* ncolX;
          double flops_b_xat = (2.0*(nrowY * ncolY)) * ncolB;
          double flops_method_2 = flops_xat + flops_b_xat;

          total_flops_method_1 += flops_method_1;
          total_flops_method_2 += flops_method_2;
          total_flops_min += MIN( flops_method_1, flops_method_2 );


          };
          };
          total_flops_method_1 *= ( (double) noperator);
          total_flops_method_2 *= ( (double) noperator);
          total_flops_min *= ( (double) noperator);
          
 
          printf("npatches=%d, noperator=%d left_max_state=%d right_max_state=%d\n", 
                  npatches,    noperator,   left_max_state,   right_max_state);

          {
          IntegerType ioperator = 0;
          for(ioperator=0; ioperator < noperator; ioperator++) {

            double sparsity_ratio_A = ((nnz_A[ioperator]/left_max_state)/left_max_state);
            double sparsity_ratio_B = ((nnz_B[ioperator]/right_max_state)/right_max_state);
  
            double fraction_in_diag_A = nnz_Adiag[ioperator]/nnz_A[ioperator];
            double fraction_in_diag_B = nnz_Bdiag[ioperator]/nnz_B[ioperator];

            printf("ioperator=%d ", ioperator);
            printf("sparsity ratio A=%6.4f, fraction in diag blocks=%6.4f ", 
                    sparsity_ratio_A,       fraction_in_diag_A );
            printf("sparsity ratio B=%6.4f, fraction in diag blocks=%6.4f ", 
                    sparsity_ratio_B,       fraction_in_diag_B );
            printf(" \n");
  
            };
          };

          printf("total_flops_method_1=%le (%6.2lf), ",
                  total_flops_method_1,     total_flops_method_1/total_flops_min );
          printf("total_flops_method_2=%le (%6.2lf), ",
                  total_flops_method_2,     total_flops_method_2/total_flops_min);
          printf("total_flops_min=%le \n",
                  total_flops_min );



         /*
          * ----------------------------
          * write out number of nonzeros
          * ----------------------------
          */
         if (idebug >= 2) {
           print_nnz( noperator, npatches, icall, 
                      left_patch_size_, right_patch_size_,
                      gnnz_A_, gnnz_B_ );
           icall++;
           };
        
  };

  if (idebug >= 1) {
          printf("setup_vbatch:memory Abatch (%f GBytes) Bbatch (%f GBytes)\n",
                 (double) nbytes_Abatch / (giga),
                 (double) nbytes_Bbatch / (giga) );
  };


  *pAbatch = Abatch_;
  *pBbatch = Bbatch_;
  *pleft_patch_start = left_patch_start_;
  *pright_patch_start = right_patch_start_;
  *pxy_patch_start = xy_patch_start_;

  *pld_Abatch = ld_Abatch;
  *pld_Bbatch = ld_Bbatch;
}
          


int ICEIL2(const IntegerType& x,const IntegerType& n)
{
	return	(( (x) + (n)-1 )/(n));
}

int indx2f2(const IntegerType& i,const IntegerType& j,const IntegerType& lda)
{
	return (((i)-1) + ((j)-1)*(lda));
}
