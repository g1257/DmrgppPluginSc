#ifndef DMRG_VBATCH_H
#define DMRG_VBATCH_H 1

#include <stdlib.h>
#include <stdio.h>
#include <assert.h>
#include <string.h>

#include "dmrg_types.h"

#ifdef USE_INTEL_MKL
#include "dmrg_mkl.h"
#endif



#ifdef _OPENMP
#include <omp.h>
#define dmrg_get_wtime() (omp_get_wtime())
#else
#include <time.h>
#define dmrg_get_wtime() (   ((double) clock())/CLOCKS_PER_SEC )
#endif









#ifndef ICEIL
#define ICEIL( x, n)  (( (x) + (n)-1 )/(n))
#endif

#ifndef indx2f
#define indx2f(i,j,lda)  (((i)-1) + ((j)-1)*(lda))
#endif

#ifdef __cplusplus
extern "C" {
#endif

extern
void dmrg_init();

extern
void dmrg_finalize();

extern
void dmrg_memcpy(void *dest, const void *src, size_t n);

extern
int dmrg_is_managed( const void *ptr );

#ifdef USE_MAGMA

extern
int dmrg_get_ngpu();

extern
int dmrg_set_max_gpus(const int max_gpus);

extern
void dmrg_set_readonly( void *devPtr, size_t nbytes, int device);

extern
void dmrg_unset_readonly( void *devPtr, size_t nbytes, int device);

extern
void dmrg_prefetch_to_device( void *unified_memory_ptr, size_t nbytes, int idevice );



#endif

extern
void *dmrg_malloc( const size_t alloc_size );

extern
void dmrg_lacpy(  const char uplo,
                  const int m, const int n, 
                  const FpType *src, const int ld_src, 
                        FpType *dest, const int ld_dest );


extern
void  dmrg_free( void *a_ptr );

extern void
dmrg_dgetvector( const int n, 
                 const FpType *dx_src, const int incx, 
                       FpType *hy_dst, const int incy );

extern void
dmrg_dsetvector( const int n, 
                 const FpType *hx_src, const int incx, 
                       FpType *dy_dst, const int incy );

extern void
dmrg_dgetmatrix( const int m, const int n, 
                 const FpType *dA_src, const int ldda, 
                       FpType *hB_dst, const int ldb );

extern void
dmrg_dsetmatrix( const int m, const int n, 
                 const FpType *hA_src, const int lda, 
                       FpType *dB_dst, const int lddb );
        
extern
void dmrg_Xgemm_vbatch( char transa_array[],
                        char transb_array[],
                        int  m_array[],
                        int  n_array[],
                        int  k_array[],
                        FpType alpha_array[],
                        FpType *a_array[], int    lda_array[],
                        FpType *b_array[], int    ldb_array[],
                        FpType beta_array[],
                        FpType *c_array[], int    ldc_array[],
                        int group_count, 
                        int group_size[] );

extern
void apply_Htarget_vbatch( 
                    int noperator,
                    int npatches, 
                    IntegerType left_patch_start_[],
                    IntegerType right_patch_start_[],
                    IntegerType xy_patch_start_[],
                    FpType Abatch_[], int ld_Abatch,
                    FpType Bbatch_[], int ld_Bbatch,
                    FpType vin_[],
                    FpType vout_[]);



extern
void apply_Htarget_sparse( 
                    int noperator,
                    int npatches, 
                    IntegerType left_patch_start_[],
                    IntegerType right_patch_start_[],
                    IntegerType xy_patch_start_[],

                    IntegerType nC_[],
                    FpType *gAbatch_[], int ld_gAbatch[],
                    FpType *gBbatch_[], int ld_gBbatch[],

                    FpType X_[],
                    FpType Y_[]);
#ifdef __cplusplus
}
#endif

#endif
