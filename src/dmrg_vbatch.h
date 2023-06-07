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

int MIN(const IntegerType& x,const IntegerType& y);
int MAX(const IntegerType& x,const IntegerType& y);
int indx2f(const IntegerType& i,const IntegerType& j,const IntegerType& lda);
int ICEIL(const IntegerType& x,const IntegerType& n);
int index3(const IntegerType& ipatch,const IntegerType& jpatch,const IntegerType& ioperator,const IntegerType& npatches);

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
IntegerType dmrg_is_managed( const void *ptr );

#ifdef USE_MAGMA

extern
IntegerType dmrg_get_ngpu();

extern
IntegerType dmrg_set_max_gpus(const IntegerType max_gpus);

extern
void dmrg_set_readonly( void *devPtr, size_t nbytes, IntegerType device);

extern
void dmrg_unset_readonly( void *devPtr, size_t nbytes, IntegerType device);

extern
void dmrg_prefetch_to_device( void *unified_memory_ptr, size_t nbytes, IntegerType idevice );



#endif

extern
void *dmrg_malloc( const size_t alloc_size );

extern
void dmrg_lacpy(  const char uplo,
                  const IntegerType m, const IntegerType n, 
                  const FpType *src, const IntegerType ld_src, 
                        FpType *dest, const IntegerType ld_dest );


extern
void  dmrg_free( void *a_ptr );

extern void
dmrg_dgetvector( const IntegerType n, 
                 const FpType *dx_src, const IntegerType incx, 
                       FpType *hy_dst, const IntegerType incy );

extern void
dmrg_dsetvector( const IntegerType n, 
                 const FpType *hx_src, const IntegerType incx, 
                       FpType *dy_dst, const IntegerType incy );

extern void
dmrg_dgetmatrix( const IntegerType m, const IntegerType n, 
                 const FpType *dA_src, const IntegerType ldda, 
                       FpType *hB_dst, const IntegerType ldb );

extern void
dmrg_dsetmatrix( const IntegerType m, const IntegerType n, 
                 const FpType *hA_src, const IntegerType lda, 
                       FpType *dB_dst, const IntegerType lddb );
        
extern
void dmrg_Xgemm_vbatch( char transa_array[],
                        char transb_array[],
                        IntegerType  m_array[],
                        IntegerType  n_array[],
                        IntegerType  k_array[],
                        FpType alpha_array[],
                        FpType *a_array[], IntegerType    lda_array[],
                        FpType *b_array[], IntegerType    ldb_array[],
                        FpType beta_array[],
                        FpType *c_array[], IntegerType    ldc_array[],
                        IntegerType group_count, 
                        IntegerType group_size[] );

extern
void apply_Htarget_vbatch( 
                    IntegerType noperator,
                    IntegerType npatches, 
                    IntegerType left_patch_start_[],
                    IntegerType right_patch_start_[],
                    IntegerType xy_patch_start_[],
                    FpType Abatch_[], IntegerType ld_Abatch,
                    FpType Bbatch_[], IntegerType ld_Bbatch,
                    FpType vin_[],
                    FpType vout_[]);



extern
void apply_Htarget_sparse( 
                    IntegerType noperator,
                    IntegerType npatches, 
                    IntegerType left_patch_start_[],
                    IntegerType right_patch_start_[],
                    IntegerType xy_patch_start_[],

                    IntegerType nC_[],
                    FpType *gAbatch_[], IntegerType ld_gAbatch[],
                    FpType *gBbatch_[], IntegerType ld_gBbatch[],

                    FpType X_[],
                    FpType Y_[]);
#ifdef __cplusplus
}
#endif

#endif
