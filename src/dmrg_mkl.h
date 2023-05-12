#ifndef DMRG_MKL_H
#define DMRG_MKL_H 1

#include <complex.h>
#include "mkl.h"

/*
 ------------------------------
 polymorphism supported in C++
 ------------------------------
*/

#ifdef __cplusplus

static
void cblas_Xgemm_batch(const CBLAS_LAYOUT Layout, 
                       const CBLAS_TRANSPOSE * transa_array, const CBLAS_TRANSPOSE * transb_array, 
                       const MKL_INT * m_array, const MKL_INT * n_array, const MKL_INT * k_array, 
                       const float *alpha_array, 
                       const float **a_array, const MKL_INT * lda_array, 
                       const float **b_array, const MKL_INT * ldb_array, 
                       const float *beta_array, 
                       float **c_array, const MKL_INT * ldc_array, 
                       const MKL_INT group_count, const MKL_INT * group_size)
{
    cblas_sgemm_batch( Layout, 
                       transa_array, transb_array,
                       m_array, n_array, k_array,
                       alpha_array,
                       a_array, lda_array,
                       b_array, ldb_array,
                       beta_array,
                       c_array, ldc_array,
                       group_count, group_size );
}




static
void cblas_Xgemm_batch(const CBLAS_LAYOUT Layout, 
                       const CBLAS_TRANSPOSE * transa_array, const CBLAS_TRANSPOSE * transb_array, 
                       const MKL_INT * m_array, const MKL_INT * n_array, const MKL_INT * k_array, 
                       const double *alpha_array, 
                       const double **a_array, const MKL_INT * lda_array, 
                       const double **b_array, const MKL_INT * ldb_array, 
                       const double *beta_array, 
                       double **c_array, const MKL_INT * ldc_array, 
                       const MKL_INT group_count, const MKL_INT * group_size)
{
    cblas_dgemm_batch( Layout, 
                       transa_array, transb_array,
                       m_array, n_array, k_array,
                       alpha_array,
                       a_array, lda_array,
                       b_array, ldb_array,
                       beta_array,
                       c_array, ldc_array,
                       group_count, group_size );
}




static
void cblas_Xgemm_batch(const CBLAS_LAYOUT Layout, 
                       const CBLAS_TRANSPOSE * transa_array, const CBLAS_TRANSPOSE * transb_array, 
                       const MKL_INT * m_array, const MKL_INT * n_array, const MKL_INT * k_array, 
                       const _Complex *alpha_array, 
                       const _Complex **a_array, const MKL_INT * lda_array, 
                       const _Complex **b_array, const MKL_INT * ldb_array, 
                       const _Complex *beta_array, 
                       _Complex **c_array, const MKL_INT * ldc_array, 
                       const MKL_INT group_count, const MKL_INT * group_size)
{
    cblas_cgemm_batch( Layout, 
                       transa_array, transb_array,
                       m_array, n_array, k_array,
                       alpha_array,
                       a_array, lda_array,
                       b_array, ldb_array,
                       beta_array,
                       c_array, ldc_array,
                       group_count, group_size );
}




static
void cblas_Xgemm_batch(const CBLAS_LAYOUT Layout, 
                       const CBLAS_TRANSPOSE * transa_array, const CBLAS_TRANSPOSE * transb_array, 
                       const MKL_INT * m_array, const MKL_INT * n_array, const MKL_INT * k_array, 
                       const std::complex<double> *alpha_array, 
                       const std::complex<double> **a_array, const MKL_INT * lda_array, 
                       const std::complex<double> **b_array, const MKL_INT * ldb_array, 
                       const std::complex<double> *beta_array, 
                       std::complex<double> **c_array, const MKL_INT * ldc_array, 
                       const MKL_INT group_count, const MKL_INT * group_size)
{
    cblas_sgemm_batch( Layout, 
                       transa_array, transb_array,
                       m_array, n_array, k_array,
                       alpha_array,
                       a_array, lda_array,
                       b_array, ldb_array,
                       beta_array,
                       c_array, ldc_array,
                       group_count, group_size );
}

#else
  /*
   * --------------
   * simple C99 way
   * --------------
   */

  #if defined(USE_COMPLEX_Z)
    #define cblas_Xgemm_batch  cblas_zgemm_batch
  #elif defined(USE_COMPLEX_C)
    #define cblas_Xgemm_batch  cblas_cgemm_batch
  #elif defined(USE_FLOAT)
    #define cblas_Xgemm_batch  cblas_sgemm_batch
  #else
    #define cblas_Xgemm_batch  cblas_dgemm_batch
  #endif

#endif


#endif
