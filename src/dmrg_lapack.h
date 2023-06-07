#ifndef DMRG_LAPACK_H
#define DMRG_LAPACK_H

/*
 -----------------------------
 polymorphism supported in C++
 -----------------------------
 */

#if defined(USE_COMPLEX_Z)

   extern "C" void zlacpy_( const char *uplo,
              const IntegerType *m, const IntegerType *n,
              const std::complex<double> *A, const IntegerType *lda,
                    std::complex<double> *B, const IntegerType *ldb );

  static
  void Xlacpy_(const char *uplo, const IntegerType *m, const IntegerType *n, 
                           const std::complex<double> *A, const IntegerType *lda, 
                           std::complex<double> *B, const IntegerType *ldb) {
        zlacpy_( uplo, m, n, A, lda, B, ldb );
  }
#else
extern "C" void dlacpy_( const char *uplo,
              const IntegerType *m, const IntegerType *n,
              const double *A, const IntegerType *lda,
                    double *B, const IntegerType *ldb );
  static
  void Xlacpy_( const char *uplo, const IntegerType *m, const IntegerType *n,
                           const double *A, const IntegerType *lda,
                           double *B, const IntegerType *ldb) {
        dlacpy_( uplo, m, n, A, lda, B, ldb );
  }
#endif


/*
 -----------------------------
 polymorphism supported in C++
 -----------------------------
 */

#if defined(USE_COMPLEX_Z)
extern "C" void zgemm_( const char *transa, const char *transb,
             const IntegerType *m, const IntegerType *n, const IntegerType *k,
             const std::complex<double> *alpha,
             const std::complex<double> *A, const IntegerType *lda,
             const std::complex<double> *B, const IntegerType *ldb,
             const std::complex<double> *beta,
                   std::complex<double> *C, const IntegerType *ldc );

static
void Xgemm_(const char *transA, const char *transB,
           const IntegerType *m, const IntegerType *n, const IntegerType *k,
           const std::complex<double> *alpha, const std::complex<double> *A, const IntegerType *lda,
                                   const std::complex<double> *B, const IntegerType *ldb,
           const std::complex<double> *beta,   std::complex<double> *C, const IntegerType *ldc) {
   zgemm_( transA, transB,
           m, n, k, 
           alpha,  A, lda,
                   B, ldb,
           beta,   C, ldc);
}
#else
extern "C" void dgemm_( const char *transa, const char *transb,
             const IntegerType *m, const IntegerType *n, const IntegerType *k,
             const double *alpha,
             const double *A, const IntegerType *lda,
             const double *B, const IntegerType *ldb,
             const double *beta,
                   double *C, const IntegerType *ldc );

static
void Xgemm_( const char *transA, const char *transB,
           const IntegerType *m, const IntegerType *n, const IntegerType *k,
           const double *alpha,  const double *A, IntegerType *lda,
                           const double *B, const IntegerType *ldb,
           const double *beta,   double *C, const IntegerType *ldc) {
   dgemm_( transA, transB,
           m, n, k,
           alpha,  A, lda,
                   B, ldb,
           beta,   C, ldc);
}
#endif



/*
 -----------------------------
 polymorphism supported in C++
 -----------------------------
 */
#if defined(USE_COMPLEX_Z)
extern "C" void zcopy_( const IntegerType *n,
             const std::complex<double> *x, const IntegerType *incx,
                   std::complex<double> *y, const IntegerType *incy );

static
void Xcopy_( const IntegerType *n, const std::complex<double> *X, const IntegerType *incX, std::complex<double> *Y, const IntegerType *incY) {
      zcopy_( n, X, incX, Y, incY);
}
#else
extern "C" void dcopy_( const IntegerType *n,
             const double *x, const IntegerType *incx,
                   double *y, const IntegerType *incy );
static
void Xcopy_( const IntegerType *n, const double *X, const IntegerType *incX, double *Y, const IntegerType *incY) {
      dcopy_( n, X, incX, Y, incY);
}
#endif

#endif
