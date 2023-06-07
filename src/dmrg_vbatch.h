#ifndef DMRG_VBATCH_H
#define DMRG_VBATCH_H

//#include <stdlib.h>
//#include <stdio.h>
//#include <assert.h>
//#include <string.h>

#include "Vector.h"
#include "dmrg_types.h"

#ifdef USE_INTEL_MKL
#include "dmrg_mkl.h"
#endif

#ifdef _OPENMP
#include <omp.h>
#define dmrg_get_wtime() (omp_get_wtime())
#else
#include <time.h>
#define dmrg_get_wtime() ( ((double) clock())/CLOCKS_PER_SEC )
#endif


typedef PsimagLite::Vector<IntegerType>::Type VectorIntegerType;

SizeType MIN(const SizeType& x,const SizeType& y);
SizeType MAX(const SizeType& x,const SizeType& y);
SizeType indx2f(const SizeType& i,const SizeType& j,const SizeType& lda);
SizeType ICEIL(const SizeType& x,const SizeType& n);
SizeType index3(const SizeType& ipatch,const SizeType& jpatch,const SizeType& ioperator,const SizeType& npatches);


void dmrg_init();

void dmrg_finalize();

void dmrg_memcpy(void *dest, const void *src, SizeType n);

IntegerType dmrg_is_managed( const void *ptr );

#ifdef USE_MAGMA

IntegerType dmrg_get_ngpu();

IntegerType dmrg_set_max_gpus(const IntegerType max_gpus);

void dmrg_set_readonly( void *devPtr, SizeType nbytes, IntegerType device);

void dmrg_unset_readonly( void *devPtr, SizeType nbytes, IntegerType device);

void dmrg_prefetch_to_device( void *unified_memory_ptr, SizeType nbytes, IntegerType idevice );

#endif
/*
extern
void *dmrg_malloc( const size_t alloc_size );
*/

template<typename T>	
void dmrg_lacpy(  const char uplo,
                  const IntegerType m, const IntegerType n, 
                  const T *src, const IntegerType ld_src, 
                        T *dest, const IntegerType ld_dest );


void  dmrg_free( void *a_ptr );

template<typename T>	
void dmrg_dgetvector( const IntegerType n, 
                 const T *dx_src, const IntegerType incx, 
                       T *hy_dst, const IntegerType incy );


template<typename T>
void dmrg_dsetvector( const IntegerType n, 
                 const T *hx_src, const IntegerType incx, 
                       T *dy_dst, const IntegerType incy );


template<typename T>	
void dmrg_dgetmatrix( const IntegerType m, const IntegerType n, 
                 const T *dA_src, const IntegerType ldda, 
                       T *hB_dst, const IntegerType ldb );


template<typename T>	
void dmrg_dsetmatrix( const IntegerType m, const IntegerType n, 
                 const T *hA_src, const IntegerType lda, 
                       T *dB_dst, const IntegerType lddb );
        
template<typename T>	
void dmrg_Xgemm_vbatch( char transa_array[],
                        char transb_array[],
                        VectorIntegerType  m_array,
                        VectorIntegerType  n_array,
                        VectorIntegerType  k_array,
                        T alpha_array[],
                        T* a_array[], 
			VectorIntegerType    lda_array,
                        T* b_array[], 
			VectorIntegerType    ldb_array,
                        T beta_array[],
                        T* c_array[], 
			IntegerType    ldc_array,
                        IntegerType group_count, 
                        VectorIntegerType group_size );

/*
extern
template<typename T>	
void apply_Htarget_vbatch( 
                    IntegerType noperator,
                    IntegerType npatches, 
                    IntegerType left_patch_start_[],
                    IntegerType right_patch_start_[],
                    IntegerType xy_patch_start_[],
                    T Abatch_[], 
		    IntegerType ld_Abatch,
                    T Bbatch_[], 
		    IntegerType ld_Bbatch,
                    T vin_[],
                    T vout_[]);
*/

template<typename T>	
void apply_Htarget_sparse( 
                    IntegerType noperator,
                    IntegerType npatches, 
                    IntegerType left_patch_start_[],
                    IntegerType right_patch_start_[],
                    IntegerType xy_patch_start_[],

                    IntegerType nC_[],
                    T *gAbatch_[], IntegerType ld_gAbatch[],
                    T *gBbatch_[], IntegerType ld_gBbatch[],

                    T X_[],
                    T Y_[]);

#endif
