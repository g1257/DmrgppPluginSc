
#include "dmrg_types.h"

#include "dmrg_vbatch.h"
#ifdef _OPENMP
#include <omp.h>
#endif

void apply_Htarget_vbatch( 
                    IntegerType noperator,
                    IntegerType npatches, 
                    IntegerType left_patch_start_[],
                    IntegerType right_patch_start_[],
                    IntegerType xy_patch_start_[],
                    FpType Abatch_[], IntegerType ld_Abatch,
                    FpType Bbatch_[], IntegerType ld_Bbatch,
                    FpType X_[],
                    FpType Y_[])

#define left_patch_start(i) left_patch_start_[(i)-1]
#define right_patch_start(i) right_patch_start_[(i)-1]
#define xy_patch_start(i) xy_patch_start_[(i)-1]
#define Abatch(i,j) Abatch_[ indx2f(i,j,ld_Abatch) ]
#define Bbatch(i,j) Bbatch_[ indx2f(i,j,ld_Bbatch) ]
#define X(i) X_[(i)-1]
#define Y(i) Y_[(i)-1]
{
 const IntegerType idebug = 1;
 const IntegerType ialign = 32;
 const double giga = 1000.0*1000.0*1000.0;

 double gflops1 = (double) 0.0;
 double gflops2 = (double) 0.0;
 double time_1st_vbatch = (double) 0.0;
 double time_2nd_vbatch = (double) 0.0;

 size_t nbytes_BX = 0;

/*
 ------------------
 compute  Y = H * X
 ------------------
*/
 IntegerType ipatch = 0;
 IntegerType jpatch = 0;
 IntegerType left_max_states  = left_patch_start(npatches+1)-1;
 IntegerType right_max_states = right_patch_start(npatches+1)-1;


 IntegerType left_patch_size_[npatches];
 IntegerType right_patch_size_[npatches];
#define left_patch_size(i) left_patch_size_[(i)-1]
#define right_patch_size(i) right_patch_size_[(i)-1]

 for(ipatch=1; ipatch <= npatches; ipatch++) {
     IntegerType L1 = left_patch_start(ipatch);
     IntegerType L2 = left_patch_start(ipatch+1)-1;
    
     left_patch_size(ipatch) =  L2 - L1 + 1;
     };
 for(ipatch=1; ipatch <= npatches; ipatch++) {
    IntegerType  R1 = right_patch_start(ipatch);
    IntegerType  R2 = right_patch_start(ipatch+1)-1;
    right_patch_size(ipatch) = R2 - R1 + 1;
    };

 IntegerType ngroups = npatches;
 IntegerType ngroups_dim = ialign * ICEIL( ngroups, ialign );
 IntegerType batch_size = ngroups * noperator;
 IntegerType batch_size_dim = ialign * ICEIL( batch_size, ialign );

 FpType alpha_array_[ngroups_dim];
 FpType beta_array_[ngroups_dim];
 FpType *a_array_[batch_size_dim];
 FpType *b_array_[batch_size_dim];
 FpType *c_array_[batch_size_dim];

 IntegerType m_array_[ngroups_dim]; 
 IntegerType n_array_[ngroups_dim]; 
 IntegerType k_array_[ngroups_dim]; 
 IntegerType group_size_[ngroups_dim]; 
 IntegerType lda_array_[batch_size_dim];
 IntegerType ldb_array_[batch_size_dim];
 IntegerType ldc_array_[batch_size_dim];

 char transa_array_[ngroups_dim];
 char transb_array_[ngroups_dim];

#define transa_array(i) transa_array_[ (i)-1]
#define transb_array(i) transb_array_[ (i)-1]
#define m_array(i) m_array_[ (i)-1]
#define n_array(i) n_array_[ (i)-1]
#define k_array(i) k_array_[ (i)-1]
#define alpha_array(i) alpha_array_[ (i)-1]
#define beta_array(i) beta_array_[ (i)-1]
#define lda_array(i) lda_array_[ (i)-1]
#define ldb_array(i) ldb_array_[ (i)-1]
#define ldc_array(i) ldc_array_[ (i)-1]
#define a_array(i) a_array_[(i)-1]
#define b_array(i) b_array_[(i)-1]
#define c_array(i) c_array_[(i)-1]
#define group_size(i) group_size_[(i)-1]

 IntegerType nrowA = left_max_states;
 IntegerType ncolA = nrowA;
 IntegerType nrowB = right_max_states;
 IntegerType ncolB = nrowB;

 

 IntegerType nrowBX = nrowB;
 IntegerType ncolBX = (ncolA * noperator );
 IntegerType ld_BX = ialign * ICEIL(nrowBX,ialign);

 nbytes_BX = ( (sizeof(FpType) * ld_BX) * (ncolA * noperator) );
 FpType *BX_ = (FpType *) dmrg_malloc( nbytes_BX );
 assert( BX_ != NULL );

#define BX(i,j) BX_[ indx2f(i,j,ld_BX) ]


 ipatch = 1;
 IntegerType idx = 1;
 for(jpatch=1; jpatch <= npatches; jpatch++) {
    IntegerType igroup = jpatch;
    IntegerType j1 = xy_patch_start(jpatch);
    IntegerType j2 = xy_patch_start(jpatch+1)-1;
    IntegerType nrowX = right_patch_size(jpatch);
    IntegerType ncolX = left_patch_size(jpatch);
    assert( (j2-j1+1) == (nrowX * ncolX) );


    /*
     --------------------------------------
     XJ = reshape( X(j1:j2), nrowX, ncolX )
     --------------------------------------
     */
    FpType *XJ = &( X(j1) );
    IntegerType ld_XJ = nrowX;
    
    IntegerType R1 = right_patch_start(jpatch);
    IntegerType R2 = right_patch_start(jpatch+1)-1;
    IntegerType L1 = left_patch_start(jpatch);
    IntegerType L2 = left_patch_start(jpatch+1)-1;
    IntegerType kmax = noperator;
    IntegerType k = 0;

    /*
     -------------------------------
     independent DGEMM in same group
     -------------------------------
     */
    group_size(igroup) = kmax;
    for(k=1; k <= kmax; k++) {
        IntegerType offsetB = (k-1)*ncolB;
        IntegerType offsetBX = (k-1)*ncolA;
    
        
        /*
        ------------------------------------------------------------------------
        BX(1:nrowBX, offsetBX + (L1:L2)) = Bbatch(1:nrowBX, offsetB + (R1:R2) ) * 
                                             XJ( 1:(R2-R1+1), 1:(L2-L1+1));
        ------------------------------------------------------------------------
        */
        transa_array(igroup) = 'N';
        transb_array(igroup) = 'N';
        IntegerType mm = nrowBX;
        IntegerType nn = L2-L1+1;
        IntegerType kk = R2-R1+1;
        m_array(igroup) = mm;
        n_array(igroup) = nn;
        k_array(igroup) = kk;

        gflops1 += ((2.0*mm)*nn)*kk;

        alpha_array(igroup) = (FpType) 1;
        beta_array(igroup) = (FpType) 0;

        c_array(idx) = &(BX(1,offsetBX+L1));  
        ldc_array(igroup) = ld_BX;

        a_array(idx) = &(Bbatch(1,offsetB+R1)); 
        lda_array(igroup) = ld_Bbatch;

        b_array(idx) = XJ;  
        ldb_array(igroup) = ld_XJ;
        idx = idx + 1;
        };
   }; 
   /*
    ------------------
    first vbatch DGEMM
    ------------------
    */
   
   time_1st_vbatch = -dmrg_get_wtime();
   dmrg_Xgemm_vbatch( transa_array_, transb_array_,
                      m_array_, n_array_, k_array_,
                      alpha_array_,  a_array_, lda_array_, b_array_, ldb_array_,
                      beta_array_,   c_array_, ldc_array_,
                      ngroups, group_size_ );
    time_1st_vbatch += dmrg_get_wtime();
    gflops1 = gflops1/(giga);
   


/*
 -------------------------------------------------
 perform computations with  Y += (BX)*transpose(A)
 -------------------------------------------------
*/
   for(ipatch=1; ipatch <= npatches; ipatch++) {
     IntegerType igroup = ipatch;
   
     IntegerType i1 = xy_patch_start(ipatch);
     IntegerType i2 = xy_patch_start(ipatch+1)-1;
   
     IntegerType R1 = right_patch_start(ipatch);
     IntegerType R2 = right_patch_start(ipatch+1)-1;
   
     IntegerType L1 = left_patch_start(ipatch);
     IntegerType L2 = left_patch_start(ipatch+1)-1;
   
     IntegerType isok = ((R2-R1+1) == right_patch_size(ipatch)) && 
                ((L2-L1+1) == left_patch_size(ipatch));
     assert(isok);

     FpType *YI = &(Y(i1));
     IntegerType nrowYI = R2-R1+1;
     IntegerType ld_YI = nrowYI;
     IntegerType ncolYI = L2-L1+1;
     assert( (i2-i1+1) == (nrowYI * ncolYI) );
   
     /*
        --------------------------------------------------------------------
        YI(1:(R2-R1+1),1:(L2-L1+1)) = BX( R1:R2,1:ncolBX) * 
                                         transpose( Abatch( L1:L2,1:ncolBX) );
        --------------------------------------------------------------------
      */
     group_size(igroup) = 1;
     transa_array(igroup) = 'N';
     transb_array(igroup) = 'T';
     IntegerType mm = nrowYI;
     IntegerType nn = ncolYI;
     IntegerType kk = ncolBX;
     m_array(igroup) = mm;
     n_array(igroup) = nn;
     k_array(igroup) = kk;
     gflops2 += ((2.0*mm)*nn)*kk;
     alpha_array(igroup) = (FpType) 1;
     beta_array(igroup) = (FpType) 0;
     a_array(igroup) =  &(BX(R1,1));
     lda_array(igroup) = ld_BX;
     b_array(igroup) = &(Abatch(L1,1));
     ldb_array(igroup) = ld_Abatch;
     c_array(igroup) = YI;
     ldc_array(igroup) = ld_YI;
     };
     ngroups = npatches;


     
   /*
    ------------------
    second vbatch DGEMM
    ------------------
    */
   time_2nd_vbatch = -dmrg_get_wtime();   
   dmrg_Xgemm_vbatch( transa_array_, transb_array_,
                      m_array_, n_array_, k_array_,
                      alpha_array_,  a_array_, lda_array_, b_array_, ldb_array_,
                      beta_array_,   c_array_, ldc_array_,
                      ngroups, group_size_ );
   time_2nd_vbatch += dmrg_get_wtime();
   gflops2 = gflops2/(giga);

   if (idebug >= 1) {
   printf("1st vbatch %lf gflops/sec (gflops1=%lf,time=%lf)\n", 
          gflops1/time_1st_vbatch,  gflops1, time_1st_vbatch );
   printf("2nd vbatch %lf gflops/sec (gflops2=%lf,time=%lf)\n", 
          gflops2/time_2nd_vbatch, gflops2, time_2nd_vbatch );

   printf("overall %lf gflops/sec\n", 
           (gflops1+gflops2)/(time_1st_vbatch + time_2nd_vbatch) );
   printf("memory BX(%lf GBytes)\n",
          (double) nbytes_BX/(giga) );
   };
     


 dmrg_free( (void *) BX_ );
}
