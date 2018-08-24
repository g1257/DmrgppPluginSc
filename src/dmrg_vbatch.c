#include "dmrg_types.h"

#include "dmrg_vbatch.h"
#include "dmrg_lapack.h"

#define USE_MALLOC

#ifdef USE_INTEL_MKL
#include "mkl.h"
#endif

   static int is_initialized = 0;

#ifdef USE_MAGMA
#undef USE_MALLOC
#define USE_MALLOC 

#include "dmrg_magma.h"

#define MAXGPUS 8
   static magma_queue_t queue_array[MAXGPUS];
   static magma_device_t device_array[MAXGPUS];
   static int ngpu = 0;

   static magma_queue_t queue = 0;
   static int device = 0;

#endif


void dmrg_init()
{
  if (!is_initialized) {
     is_initialized = 1;

#ifdef USE_MAGMA
     const int idebug = 1;

     device = 0;
     magma_init();

     magma_getdevices( device_array, MAXGPUS, &ngpu );
     assert( ngpu >= 1 );

      
     if (idebug >= 1) {
         printf("dmrg_init: ngpu = %d \n",ngpu);
     };


     int idev = 0;
     for (idev = 0; idev < ngpu; idev++) {
       device = device_array[idev];

       magma_setdevice( device );
       magma_queue_create( device, &queue );
       assert( queue != 0 );
       queue_array[idev] = queue;
     };

     idev = 0;
     queue = queue_array[idev];
     device = device_array[idev];


#endif
     };

}

void dmrg_Xgetvector( const int n, 
                      const FpType *dx_src, const int incx, 
                            FpType *hy_dst, const int incy )
{
#ifdef USE_MAGMA
 magma_Xgetvector(n, 
                  dx_src, incx, 
                  hy_dst, incy, 
                  queue );
#else
 Xcopy_( &n, 
         dx_src, &incx, 
         hy_dst, &incy );
#endif
}


void dmrg_Xsetvector(  const int n,  
                       const FpType *hx_src,  const int incx, 
                             FpType *dy_dst,  const int incy )
{
#ifdef USE_MAGMA
 magma_Xsetvector(  n,
                    hx_src, incx,
                    dy_dst, incy,
                    queue );
#else
 Xcopy_( &n, 
          hx_src, &incx, 
          dy_dst, &incy );
#endif
}


void dmrg_Xgetmatrix( const int m, const int n, 
                      const FpType *dA_src, const int ldda, 
                            FpType *hB_dst, const int ldb )
{
#ifdef USE_MAGMA
  magma_Xgetmatrix( m,n,
                    dA_src, ldda,
                    hB_dst, ldb,
                    queue );
#else
 const char *uplo = "A";
 Xlacpy_( uplo, &m, &n, 
          dA_src, &ldda, 
          hB_dst, &ldb );
#endif
}


void dmrg_Xsetmatrix( const int m, const int n, 
                      const FpType *hA_src, const int lda, 
                            FpType *dB_dst, const int lddb )
{
#ifdef USE_MAGMA
 magma_Xsetmatrix( m,n,
                   hA_src, lda,
                   dB_dst, lddb,
                   queue );
#else
 const char *uplo = "A";
 Xlacpy_( uplo, &m, &n, hA_src, &lda, dB_dst, &lddb );
#endif
}

void dmrg_Xgemm_vbatch( char ctransa_array[],
                        char ctransb_array[],
                        int  m_array[],
                        int  n_array[],
                        int  k_array[],
                        FpType alpha_array[],
                        FpType * a_array[], int    lda_array[],
                        FpType * b_array[], int    ldb_array[],
                        FpType beta_array[],
                        FpType *c_array[], int    ldc_array[],
                        int group_count, 
                        int group_size[] )
{

const int idebug = 1;
double gflops = 0;
double elapsed_time = 0;

 if (idebug >= 1) {
  elapsed_time = -dmrg_get_wtime();
  int igroup = 0;

  for(igroup=0; igroup < group_count; igroup++) {

      gflops += ( (double) m_array[igroup]) * 
                ( (double) n_array[igroup]) * 
                ( (double) k_array[igroup]) * 
                ( (double) group_size[igroup]) *
                2.0;
      };
   gflops = gflops/(1000.0*1000.0*1000.0);
   };


#ifdef USE_INTEL_MKL
  {

  MKL_INT m_array_mkl[group_count];
  MKL_INT n_array_mkl[group_count];
  MKL_INT k_array_mkl[group_count];

  MKL_INT lda_array_mkl[group_count];
  MKL_INT ldb_array_mkl[group_count];
  MKL_INT ldc_array_mkl[group_count];

  MKL_INT group_size_mkl[group_count];

  CBLAS_TRANSPOSE transa_array[group_count];
  CBLAS_TRANSPOSE transb_array[group_count];

  MKL_INT group_count_mkl = group_count;

  int igroup = 0;
  for(igroup=0; igroup < group_count; igroup++) {
      char transa = ctransa_array[igroup];
      char transb = ctransb_array[igroup];
      int is_transa = (transa == 'T') || (transa == 't');
      int is_transb = (transb == 'T') || (transb == 't');
  
      transa_array[igroup] = is_transa ?  CblasTrans : CblasNoTrans;
      transb_array[igroup] = is_transb ?  CblasTrans : CblasNoTrans;
 
      m_array_mkl[igroup] = m_array[igroup];
      n_array_mkl[igroup] = n_array[igroup];
      k_array_mkl[igroup] = k_array[igroup];


      lda_array_mkl[igroup] = lda_array[igroup];
      ldb_array_mkl[igroup] = ldb_array[igroup];
      ldc_array_mkl[igroup] = ldc_array[igroup];

      group_size_mkl[igroup] = group_size[igroup];
      };


  cblas_Xgemm_batch( CblasColMajor, 
                     transa_array, transb_array,
                     m_array_mkl, n_array_mkl, k_array_mkl,
                     alpha_array,  (const FpType **) &(a_array[0]), lda_array_mkl, 
                                   (const FpType **) &(b_array[0]), ldb_array_mkl,
                     beta_array,   c_array, ldc_array_mkl,
                     group_count_mkl, group_size_mkl );

   
   };
#else
   /*
    ---------------------
    expand out the groups
    ---------------------
    */
  int batch_size = 0;
  int igroup = 0;
  for(igroup=0; igroup < group_count; igroup++) {
     batch_size += group_size[igroup];
     };

  /*
   ----------------------------------------------------------
   Note magma_Xgemm_vbatched need arrays of size batch_size+1
   Set vbatch_dim to be multiple of 32 for better alignment in memory
   ----------------------------------------------------------
   */
  const int ialign = 32;
  int vbatch_dim = ialign * ICEIL( (batch_size+1),ialign );
#ifdef USE_MALLOC
  FpType *alpha_vbatch = (FpType *) dmrg_malloc( sizeof(FpType) * (vbatch_dim));

  FpType *beta_vbatch = (FpType *) dmrg_malloc( sizeof(FpType) * (vbatch_dim));
  int *m_vbatch = (int *) dmrg_malloc(sizeof(int) * (vbatch_dim));
  int *n_vbatch = (int *) dmrg_malloc(sizeof(int) * (vbatch_dim));
  int *k_vbatch = (int *) dmrg_malloc(sizeof(int) * (vbatch_dim));
  char *transa_vbatch = (char *) dmrg_malloc(sizeof(char) *(vbatch_dim));
  char *transb_vbatch = (char *) dmrg_malloc(sizeof(char) *(vbatch_dim));
  int *lda_vbatch = (int *) dmrg_malloc(sizeof(int)*(vbatch_dim));
  int *ldb_vbatch = (int *) dmrg_malloc(sizeof(int)*(vbatch_dim));
  int *ldc_vbatch = (int *) dmrg_malloc(sizeof(int)*(vbatch_dim));

  FpType **a_vbatch = (FpType **) dmrg_malloc( sizeof(FpType *) * (vbatch_dim));
  FpType **b_vbatch = (FpType **) dmrg_malloc( sizeof(FpType *) * (vbatch_dim));
  FpType **c_vbatch = (FpType **) dmrg_malloc( sizeof(FpType *) * (vbatch_dim));

  assert( alpha_vbatch != NULL );
  assert( beta_vbatch != NULL );

  assert( m_vbatch != NULL );
  assert( n_vbatch != NULL);
  assert( k_vbatch != NULL);

  assert( transa_vbatch != NULL );
  assert( transb_vbatch != NULL );

  assert( lda_vbatch != NULL );
  assert( ldb_vbatch != NULL );
  assert( ldc_vbatch != NULL );

  assert( a_vbatch != NULL );
  assert( b_vbatch != NULL );
  assert( c_vbatch != NULL );

#else
  FpType alpha_vbatch[vbatch_dim];
  FpType beta_vbatch[vbatch_dim];
  int m_vbatch[vbatch_dim];
  int n_vbatch[vbatch_dim];
  int k_vbatch[vbatch_dim];
  char transa_vbatch[vbatch_dim];
  char transb_vbatch[vbatch_dim];
  int lda_vbatch[vbatch_dim];
  int ldb_vbatch[vbatch_dim];
  int ldc_vbatch[vbatch_dim];

  FpType **a_vbatch = a_array;
  FpType **b_vbatch = b_array;
  FpType **c_vbatch = c_array;

#endif

  int idx = 0;
  for(igroup=0; igroup < group_count; igroup++) {
      int i = 0;
      for(i=0; i < group_size[igroup]; i++) {
         transa_vbatch[idx] =  ctransa_array[igroup];
         transb_vbatch[idx] =  ctransb_array[igroup];

         m_vbatch[idx] = m_array[igroup];
         n_vbatch[idx] = n_array[igroup];
         k_vbatch[idx] = k_array[igroup];

         alpha_vbatch[idx] = alpha_array[igroup];
         beta_vbatch[idx] = beta_array[igroup];
         
         lda_vbatch[idx] = lda_array[igroup];
         ldb_vbatch[idx] = ldb_array[igroup];
         ldc_vbatch[idx] = ldc_array[igroup];

         a_vbatch[idx] = a_array[idx];
         b_vbatch[idx] = b_array[idx];
         c_vbatch[idx] = c_array[idx];

         idx = idx + 1;
         };
      };
      

#ifdef USE_MAGMA
   {
   /*
    ---------------------------------------------------------------
    Note magma_Xgemm_vbatched assumes all transa, transb, alpha, beta are the same
    ---------------------------------------------------------------
    */
   int is_same_transa = 1;
   int is_same_transb = 1;
   int is_same_alpha = 1;
   int is_same_beta = 1;

   for(idx=0; idx < batch_size; idx++) {
      is_same_transa = (transa_vbatch[0] == transa_vbatch[idx]);
      if (!is_same_transa) { break; };
      };
   for(idx=0; idx < batch_size; idx++) {
      is_same_transb = (transb_vbatch[0] == transb_vbatch[idx]);
      if (!is_same_transb) { break; };
      };
   for(idx=0; idx < batch_size; idx++) {
      is_same_alpha = (alpha_vbatch[0] == alpha_vbatch[idx]);
      if (!is_same_alpha) { break; };
      };
   for(idx=0; idx < batch_size; idx++) {
      is_same_beta = (beta_vbatch[0] == beta_vbatch[idx]);
      if (!is_same_beta) { break; };
      };

   int is_same_all = is_same_transa &&
                     is_same_transb &&
                     is_same_alpha &&
                     is_same_beta;

   if (!is_same_all) {
    if (!is_same_transa) {
       fprintf(stderr,"dmrg_vbatch: is_same_transa = %d\n",
                                    is_same_transa );
       };
    if (!is_same_transb) {
       fprintf(stderr,"dmrg_vbatch: is_same_transb = %d\n",
                                    is_same_transb );
       };
    if (!is_same_alpha) {
       fprintf(stderr,"dmrg_vbatch: is_same_alpha = %d\n",
                                    is_same_alpha );
       };
    if (!is_same_beta) {
       fprintf(stderr,"dmrg_vbatch: is_same_beta = %d\n",
                                    is_same_beta );
       };
    };
   assert( is_same_all );


   int isTransA = ((transa_vbatch[0] == 'T') || (transa_vbatch[0] == 't'));
   int isTransB = ((transb_vbatch[0] == 'T') || (transb_vbatch[0] == 't'));

   magma_trans_t transA = isTransA ? MagmaTrans : MagmaNoTrans;
   magma_trans_t transB = isTransB ? MagmaTrans : MagmaNoTrans;
   
   FpType alpha = alpha_vbatch[0];
   FpType beta = beta_vbatch[0];

    /*
     * ------------
     * extra checks
     * ------------
     */
    if (idebug >= 1) {
      int i = 0;
      for(i=0; i < batch_size; i++) {
       int mm = m_vbatch[i];
       int nn = n_vbatch[i];
       int kk = k_vbatch[i];

       int lda = lda_vbatch[i];
       int ldb = ldb_vbatch[i];
       int ldc = ldc_vbatch[i];

       FpType *Amat = a_vbatch[i];
       FpType *Bmat = b_vbatch[i];
       FpType *Cmat = c_vbatch[i];

       int is_ok_mm = (mm >= 1 );
       int is_ok_nn = (nn >= 1 );
       int is_ok_kk = (kk >= 1 );

       int is_ok_mnk = is_ok_mm && 
                       is_ok_nn && 
                       is_ok_kk;
       if (!is_ok_mnk) {
         fprintf(stderr,
                "dmrg_vbatch:batch_size=%d,i=%d,mm=%d,nn=%d,kk=%d\n",
                             batch_size,   i,   mm,   nn,   kk );
         fflush(stderr);
       };

       int is_ok_lda = (lda >= 1);
       int is_ok_ldb = (ldb >= 1);
       int is_ok_ldc = (ldc >= 1);

       int is_ok_ldabc = is_ok_lda && 
                         is_ok_ldb && 
                         is_ok_ldc;

       if (!is_ok_ldabc) {
         fprintf(stderr,
                "dmrg_vbatch:batch_size=%d,i=%d,lda=%d,ldb=%d,ldc=%d\n",
                             batch_size,   i,   lda,   ldb,   ldc );
         fflush(stderr);
       };

       assert( mm >= 1 );
       assert( nn >= 1 );
       assert( kk >= 1 );

       assert( lda >= 1 );
       assert( ldb >= 1 );
       assert( ldc >= 1 );

       assert( Amat != 0 );
       assert( Bmat != 0 );
       assert( Cmat != 0 );
       };
     };


  if (ngpu == 1) { 

   magmablas_Xgemm_vbatched( transA, transB,
           m_vbatch, n_vbatch, k_vbatch,
           alpha,
           (FpType const * const *) a_vbatch, lda_vbatch, 
           (FpType const * const *) b_vbatch, ldb_vbatch,
           beta,
           c_vbatch, ldc_vbatch,
           batch_size, queue );
  }
  else {
    /*
     * --------------------------------------------
     * simple partitioning of work to multiple GPUs
     * --------------------------------------------
     */
    int inc = (batch_size + (ngpu-1))/ngpu;
    int idev = 0;
    for(idev = 0; idev < ngpu; idev++) {
       int istart = idev * inc;
       int iend = istart+inc-1;
       if (iend >= (batch_size-1)) {
           iend = batch_size-1;
           };
       int isize =  (iend - istart + 1);

       device = device_array[idev];
       queue = queue_array[idev];
       magma_setdevice( device );


       int *pm_vbatch = &(m_vbatch[istart]);
       int *pn_vbatch = &(n_vbatch[istart]);
       int *pk_vbatch = &(k_vbatch[istart]);

       FpType **pa_vbatch = &(a_vbatch[istart]);
       FpType **pb_vbatch = &(b_vbatch[istart]);
       FpType **pc_vbatch = &(c_vbatch[istart]);


       int *plda_vbatch = &(lda_vbatch[istart]);
       int *pldb_vbatch = &(ldb_vbatch[istart]);
       int *pldc_vbatch = &(ldc_vbatch[istart]);


       int pbatch_size = isize;

       if (pbatch_size >= 1) {
         magmablas_Xgemm_vbatched( transA, transB,
           pm_vbatch, pn_vbatch, pk_vbatch,
           alpha,
           (FpType const * const *) pa_vbatch, plda_vbatch, 
           (FpType const * const *) pb_vbatch, pldb_vbatch,
           beta,
           pc_vbatch, pldc_vbatch,
           pbatch_size, queue );
          };

       }; /* end for idev */

       idev = 0;
       device = device_array[idev];
       queue = queue_array[idev];

     }; /* end if (ngpu > 1) */
  };
#else
  {
  int i = 0;
  #pragma omp parallel for private(i) schedule(dynamic)
  for(i=0; i < batch_size; i++) {
     const int mm = m_vbatch[i];
     const int nn = n_vbatch[i];
     const int kk = k_vbatch[i];
     const char transa = transa_vbatch[i];
     const char transb = transb_vbatch[i];
     const FpType alpha = alpha_vbatch[i];
     const FpType beta = beta_vbatch[i];
     const int lda = lda_vbatch[i];
     const int ldb = ldb_vbatch[i];
     const int ldc = ldc_vbatch[i];
     const FpType *pa = a_vbatch[i];
     const FpType *pb = b_vbatch[i];
           FpType *pc = c_vbatch[i];
 
     Xgemm_( &transa, &transb, 
             &mm, &nn, &kk, 
             &alpha, pa, &lda, pb, &ldb,
             &beta,  pc, &ldc );
     };
   };
#endif

#ifdef USE_MALLOC
    

  dmrg_free( alpha_vbatch);
  dmrg_free( beta_vbatch);

  dmrg_free(m_vbatch);
  dmrg_free(n_vbatch);
  dmrg_free(k_vbatch);

  dmrg_free( transa_vbatch );
  dmrg_free( transb_vbatch );

  dmrg_free( lda_vbatch );
  dmrg_free( ldb_vbatch );
  dmrg_free( ldc_vbatch );

  dmrg_free( a_vbatch );
  dmrg_free( b_vbatch );
  dmrg_free( c_vbatch );

#endif

#endif

  if (idebug >= 1) {
    elapsed_time += dmrg_get_wtime();
    double gflops_per_sec = 0;
    if (elapsed_time > 0) {
       gflops_per_sec = gflops/elapsed_time;
       };

    printf("dmrg_vbatch: gflops=%lf, elapsed_time=%lf, gflops/sec=%lf\n",
                         gflops,     elapsed_time, gflops_per_sec );
    };
                         
}
