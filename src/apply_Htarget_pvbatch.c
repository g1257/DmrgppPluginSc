#include "dmrg_vbatch.h"
#ifdef _OPENMP
#include <omp.h>
#endif

void apply_Htarget_pvbatch( 
                    IntegerType noperator,
                    IntegerType npatches, 
                    long left_patch_start_[],
                    long right_patch_start_[],
                    long xy_patch_start_[],
                    double Abatch_[], desc_t descAbatch_,
                    double Bbatch_[], desc_t descBbatch_,
                    double X_[], desc_t descX_,
                    double Y_[], desc_t descY_)

#define left_patch_start(i) left_patch_start_[(i)-1]
#define right_patch_start(i) right_patch_start_[(i)-1]
#define xy_patch_start(i) xy_patch_start_[(i)-1]

#define Abatch(i,j) Abatch_[ indx2f(i,j,ld_Abatch) ]
#define Bbatch(i,j) Bbatch_[ indx2f(i,j,ld_Bbatch) ]

#define X(i) X_[(i)-1]
#define Y(i) Y_[(i)-1]
{
 const IntegerType ialign = 32;
 const double giga = 1000.0 * 1000.0 * 1000.0;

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

 double alpha_array_[ngroups_dim];
 double beta_array_[ngroups_dim];
 double *a_array_[batch_size_dim];
 double *b_array_[batch_size_dim];
 double *c_array_[batch_size_dim];

 IntegerType ia_array_[batch_size_dim];
 IntegerType ja_array_[batch_size_dim];
 IntegerType ib_array_[batch_size_dim];
 IntegerType jb_array_[batch_size_dim];
 IntegerType ic_array_[batch_size_dim];
 IntegerType jc_array_[batch_size_dim];

#define ia_array(i) ia_array_[(i)-1]
#define ja_array(i) ja_array_[(i)-1]
#define ib_array(i) ib_array_[(i)-1]
#define jb_array(i) jb_array_[(i)-1]
#define ic_array(i) ic_array_[(i)-1]
#define jc_array(i) jc_array_[(i)-1]
 
 desc_t descA_[batch_size_dim];
 desc_t descB_[batch_size_dim];
 desc_t descC_[batch_size_dim];

#define descA(i) descA_[(i)-1]
#define descB(i) descA_[(i)-1]
#define descC(i) descA_[(i)-1]

 IntegerType m_array_[ngroups_dim]; 
 IntegerType n_array_[ngroups_dim]; 
 IntegerType k_array_[ngroups_dim]; 
 IntegerType group_size_[ngroups_dim]; 



 char transa_array_[ngroups_dim];
 char transb_array_[ngroups_dim];

#define transa_array(i) transa_array_[ (i)-1]
#define transb_array(i) transb_array_[ (i)-1]
#define m_array(i) m_array_[ (i)-1]
#define n_array(i) n_array_[ (i)-1]
#define k_array(i) k_array_[ (i)-1]
#define alpha_array(i) alpha_array_[ (i)-1]
#define beta_array(i) beta_array_[ (i)-1]

// IntegerType lda_array_[batch_size_dim];
// IntegerType ldb_array_[batch_size_dim];
// IntegerType ldc_array_[batch_size_dim];
// #define lda_array(i) lda_array_[ (i)-1]
// #define ldb_array(i) ldb_array_[ (i)-1]
// #define ldc_array(i) ldc_array_[ (i)-1]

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

 IntegerType Locp_BX = Cnumroc( nrowBX, mb, 0,0,nprow );
 IntegerType Locq_BX = Cnumroc( ncolBX, nb, 0,0,npcol );

 IntegerType ld_BX = ialign * ICEIL(MAX(1,Locp_BX),ialign);

 IntegerType ld_Abatch = descAbatch_[LLD_];
 IntegerType ld_Bbatch = descBbatch_[LLD_];

 nbytes_BX = ( (sizeof(double) * ld_BX) * Locq_BX );
 double *BX_ = (double *) dmrg_malloc( nbytes_BX );
 assert( BX_ != NULL );

#define BX(i,j) BX_[ indx2f(i,j,ld_BX) ]


 /*
  ----------------
  setup list of XJ
  ----------------
  */
  desc_t descXJ_[npatches]
  double *XJ_[npatches];
#define XJ(i)  XJ_[(i)-1]
#define descXJ(i) descXJ_[(i)-1]
  for(jpatch=1; jpatch <= npatches; jpatch++) {
    long j1 = xy_patch_start(jpatch);
    long j2 = xy_patch_start(jpatch+1)-1;
    IntegerType nrowX = right_patch_size(jpatch);
    IntegerType ncolX = left_patch_size(jpatch);
    assert( (j2-j1+1) == (nrowX * ncolX) );

    IntegerType Locp_XJ = Cnumroc( nrowX, mb, 0,0,nprow);
    IntegerType Locq_XJ = Cnumroc( ncolX, nb, 0,0,npcol);
    IntegerType lld_XJ = ialign * ICEIL( MAX(1,Locp_XJ),ialign);
    IntegerType info = 0;
    desc_t descxj_;

    double *pxj = (double *) malloc( (sizeof(double) * lld_XJ) * Locq_XJ );
    assert( pxj != NULL );
    XJ(i) = pxj;
    
    IntegerType rsrc = Cindxg2p( descX_[M_], descX_[MB_], descX_[RSRC_], nprow );
    IntegerType csrc = Cindxg2p( descX_[N_], descX_[NB_], descX_[CSRC_], npcol );
    Cdescinit( &(descxj), nrowX, ncolX, mb, nb, rsrc, csrc, icontxt, lld_XJ, &info );
    assert( info ==  0);
    descXJ(jpatch) = descxj_;
   
    /*
     * ---------
     * copy data
     * ---------
     */
     {
     IntegerType ix = j1;
     IntegerType jx = 1; 
     IntegerType ic = 1;
     IntegerType jc = 1;
     for(jc=1; jc <= ncolX; jc++) {
        IntegerType inc1 = 1;
        IntegerType inc2 = 1;
        Cpdcopy( nrowX, X_, ix, jx, descX_, inc1, 
                        pxj,ic, jc, descxj_, inc2 );
        ix += nrowX;
        }
     };
     
  


 ipatch = 1;
 IntegerType idx = 1;
 for(jpatch=1; jpatch <= npatches; jpatch++) {
    IntegerType igroup = jpatch;
    long j1 = xy_patch_start(jpatch);
    long j2 = xy_patch_start(jpatch+1)-1;
    IntegerType nrowX = right_patch_size(jpatch);
    IntegerType ncolX = left_patch_size(jpatch);
    assert( (j2-j1+1) == (nrowX * ncolX) );


    /*
     --------------------------------------
     XJ = reshape( X(j1:j2), nrowX, ncolX )
     --------------------------------------
     */
    double *XJ = &( X(j1) );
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

        alpha_array(igroup) = (double) 1;
        beta_array(igroup) = (double) 0;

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
   
#ifdef _OPENMP
   time_1st_vbatch = -omp_get_wtime();
#endif
   dmrg_dgemm_vbatch( transa_array_, transb_array_,
                      m_array_, n_array_, k_array_,
                      alpha_array_,  a_array_, lda_array_, b_array_, ldb_array_,
                      beta_array_,   c_array_, ldc_array_,
                      ngroups, group_size_ );
#ifdef _OPENMP
    time_1st_vbatch += omp_get_wtime();
#endif
    gflops1 = gflops1/(giga);
   


/*
 -------------------------------------------------
 perform computations with  Y += (BX)*transpose(A)
 -------------------------------------------------
*/
   for(ipatch=1; ipatch <= npatches; ipatch++) {
     IntegerType igroup = ipatch;
   
     long i1 = xy_patch_start(ipatch);
     long i2 = xy_patch_start(ipatch+1)-1;
   
     IntegerType R1 = right_patch_start(ipatch);
     IntegerType R2 = right_patch_start(ipatch+1)-1;
   
     IntegerType L1 = left_patch_start(ipatch);
     IntegerType L2 = left_patch_start(ipatch+1)-1;
   
     IntegerType isok = ((R2-R1+1) == right_patch_size(ipatch)) && 
                ((L2-L1+1) == left_patch_size(ipatch));
     assert(isok);

     double *YI = &(Y(i1));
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
     alpha_array(igroup) = (double) 1;
     beta_array(igroup) = (double) 0;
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
#ifdef _OPENMP
   time_2nd_vbatch = -omp_get_wtime();   
#endif
   dmrg_dgemm_vbatch( transa_array_, transb_array_,
                      m_array_, n_array_, k_array_,
                      alpha_array_,  a_array_, lda_array_, b_array_, ldb_array_,
                      beta_array_,   c_array_, ldc_array_,
                      ngroups, group_size_ );
#ifdef _OPENMP
   time_2nd_vbatch += omp_get_wtime();
   gflops2 = gflops2/(giga);

   printf("1st vbatch %f gflops (gflops1=%lf,time=%lf)\n", 
          gflops1/time_1st_vbatch,  gflops1, time_1st_vbatch );
   printf("2nd vbatch %f gflops (gflops2=%lf,time=%lf)\n", 
          gflops2/time_2nd_vbatch, gflops2, time_2nd_vbatch );

   printf("overall %f gflops\n", 
          (gflops1+gflops2)/(time_1st_vbatch + time_2nd_vbatch) );

   printf("apply_Htarget_pvbatch:memory BX (%f GBytes)\n",
          (double) nbytes_BX/(giga) );

#endif
     


 dmrg_free( BX_ );
}
