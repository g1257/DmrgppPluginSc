#ifndef DMRG_MAGMA_H
#define DMRG_MAGMA_H 1



#include "cuda.h"
#include "cuda_runtime.h"
#include "magma_v2.h"
#include "magma_blas.h"


/*
 * -------------------
 * polymorphism in C++
 * -------------------
 */

#ifdef __cplusplus

static
void magmablas_Xgemm_vbatched(
    magma_trans_t transA, magma_trans_t transB, 
    magma_int_t* m, magma_int_t* n, magma_int_t* k,
    magmaFloatComplex alpha,
    magmaFloatComplex const * const * dA_array, magma_int_t* ldda,
    magmaFloatComplex const * const * dB_array, magma_int_t* lddb,
    magmaFloatComplex beta,
    magmaFloatComplex **dC_array, magma_int_t* lddc, 
    magma_int_t batchCount, magma_queue_t queue ) {

        magmablas_cgemm_vbatched(
            transA, transB,
            m, n, k,
            alpha,
            dA_array, ldda,
            dB_array, lddb,
            beta,
            dC_array, lddc,
            batchCount, queue 
            );
    }

static
void magmablas_Xgemm_vbatched(
    magma_trans_t transA, magma_trans_t transB, 
    magma_int_t* m, magma_int_t* n, magma_int_t* k,
    magmaDoubleComplex alpha,
    magmaDoubleComplex const * const * dA_array, magma_int_t* ldda,
    magmaDoubleComplex const * const * dB_array, magma_int_t* lddb,
    magmaDoubleComplex beta,
    magmaDoubleComplex **dC_array, magma_int_t* lddc, 
    magma_int_t batchCount, magma_queue_t queue ) {

        magmablas_zgemm_vbatched(
            transA, transB,
            m, n, k,
            alpha,
            dA_array, ldda,
            dB_array, lddb,
            beta,
            dC_array, lddc,
            batchCount, queue 
            );
    }

static
void magmablas_Xgemm_vbatched(
    magma_trans_t transA, magma_trans_t transB, 
    magma_int_t* m, magma_int_t* n, magma_int_t* k,
    magmaDouble alpha,
    magmaDouble const * const * dA_array, magma_int_t* ldda,
    magmaDouble const * const * dB_array, magma_int_t* lddb,
    magmaDouble beta,
    magmaDouble **dC_array, magma_int_t* lddc, 
    magma_int_t batchCount, magma_queue_t queue ) {

        magmablas_dgemm_vbatched(
            transA, transB,
            m, n, k,
            alpha,
            dA_array, ldda,
            dB_array, lddb,
            beta,
            dC_array, lddc,
            batchCount, queue 
            );
    }


static
void magmablas_Xgemm_vbatched(
    magma_trans_t transA, magma_trans_t transB, 
    magma_int_t* m, magma_int_t* n, magma_int_t* k,
    magmaFloat alpha,
    magmaFloat const * const * dA_array, magma_int_t* ldda,
    magmaFloat const * const * dB_array, magma_int_t* lddb,
    magmaFloat beta,
    magmaFloat **dC_array, magma_int_t* lddc, 
    magma_int_t batchCount, magma_queue_t queue ) {

        magmablas_sgemm_vbatched(
            transA, transB,
            m, n, k,
            alpha,
            dA_array, ldda,
            dB_array, lddb,
            beta,
            dC_array, lddc,
            batchCount, queue 
            );
    }


static
void magma_Xgetmatrix( magma_int_t m, magma_int_t n,
                       magmaDouble *dA_src, magma_int_t ldda,
                       magmaDouble *hB_dst, magma_int_t ldb,
                       magma_queue_t queue ) {

   magma_dgetmatrix(  m, n,
                      dA_sc, ldda,
                      hB_dst, ldb,
                      queue );
}

static
void magma_Xgetmatrix( magma_int_t m, magma_int_t n,
                       magmaFloat *dA_src, magma_int_t ldda,
                       magmaFloat *hB_dst, magma_int_t ldb,
                       magma_queue_t queue ) {

   magma_sgetmatrix(  m, n,
                      dA_sc, ldda,
                      hB_dst, ldb,
                      queue );
}

static
void magma_Xgetmatrix( magma_int_t m, magma_int_t n,
                       magmaFloatComplex *dA_src, magma_int_t ldda,
                       magmaFloatComplex *hB_dst, magma_int_t ldb,
                       magma_queue_t queue ) {

   magma_cgetmatrix(  m, n,
                      dA_sc, ldda,
                      hB_dst, ldb,
                      queue );
}

static
void magma_Xgetmatrix( magma_int_t m, magma_int_t n,
                       magmaDoubleComplex *dA_src, magma_int_t ldda,
                       magmaDoubleComplex *hB_dst, magma_int_t ldb,
                       magma_queue_t queue ) {

   magma_zgetmatrix(  m, n,
                      dA_sc, ldda,
                      hB_dst, ldb,
                      queue );
}


static
void magma_Xsetmatrix( magma_int_t m, magma_int_t n,
                       magmaDoubleComplex hA_src, magma_int_t lda,
                       magmaDoubleComplex dB_dst, magma_int_t lddb,
                       magma_queue_t queue ) {

     magma_zsetmatrix( m, n, 
                       hA_src, lda,
                       dB_dst, lddb,
                       queue );
}

static
void magma_Xsetmatrix( magma_int_t m, magma_int_t n,
                       magmaFloatComplex hA_src, magma_int_t lda,
                       magmaFloatComplex dB_dst, magma_int_t lddb,
                       magma_queue_t queue ) {

     magma_csetmatrix( m, n, 
                       hA_src, lda,
                       dB_dst, lddb,
                       queue );
}

static
void magma_Xsetmatrix( magma_int_t m, magma_int_t n,
                       magmaFloat hA_src, magma_int_t lda,
                       magmaFloat dB_dst, magma_int_t lddb,
                       magma_queue_t queue ) {

     magma_ssetmatrix( m, n, 
                       hA_src, lda,
                       dB_dst, lddb,
                       queue );
}

static
void magma_Xsetmatrix( magma_int_t m, magma_int_t n,
                       magmaDouble hA_src, magma_int_t lda,
                       magmaDouble dB_dst, magma_int_t lddb,
                       magma_queue_t queue ) {

     magma_dsetmatrix( m, n, 
                       hA_src, lda,
                       dB_dst, lddb,
                       queue );
}

#else

/*
 ----------------------
 No polymorphism in C99
 ----------------------
 */

  #if defined(USE_COMPLEX_Z)
  
    #define magma_Xsetmatrix magma_zsetmatrix
    #define magma_Xgetmatrix magma_zgetmatrix
  
    #define magmablas_Xgemm_vbatched magmablas_zgemm_vbatched
  
  #elif defined(USE_COMPLEX_C)

    #define magma_Xsetmatrix magma_csetmatrix
    #define magma_Xgetmatrix magma_cgetmatrix
  
    #define magmablas_Xgemm_vbatched magmablas_cgemm_vbatched

  #elif defined(USE_FLOAT)
    #define magma_Xsetmatrix magma_ssetmatrix
    #define magma_Xgetmatrix magma_sgetmatrix
  
    #define magmablas_Xgemm_vbatched magmablas_sgemm_vbatched

  #else
  
    #define magma_Xsetmatrix magma_dsetmatrix
    #define magma_Xgetmatrix magma_dgetmatrix
  
    #define magmablas_Xgemm_vbatched magmablas_dgemm_vbatched
  
  #endif



#endif

#endif
