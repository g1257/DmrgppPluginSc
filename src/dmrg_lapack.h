#ifndef DMRG_LAPACK_H
#define DMRG_LAPACK_H 1

#include <complex.h>


#ifdef __cplusplus
extern "C" {
#endif

extern
void zgemm_( const char *transa, const char *transb,
             const IntegerType *m, const IntegerType *n, const IntegerType *k,
             const std::complex<double> *alpha,
             const std::complex<double> *A, const IntegerType *lda,
             const std::complex<double> *B, const IntegerType *ldb,
             const std::complex<double> *beta,
                   std::complex<double> *C, const IntegerType *ldc );
extern
void cgemm_( const char *transa, const char *transb,
             const IntegerType *m, const IntegerType *n, const IntegerType *k,
             const float _Complex *alpha,
             const float _Complex *A, const IntegerType *lda,
             const float _Complex *B, const IntegerType *ldb,
             const float _Complex *beta,
                   float _Complex *C, const IntegerType *ldc );

extern 
void sgemm_( const char *transa, const char *transb,
             const IntegerType *m, const IntegerType *n, const IntegerType *k,
             const float *alpha,
             const float *A, const IntegerType *lda,
             const float *B, const IntegerType *ldb,
             const float *beta,
                   float *C, const IntegerType *ldc );
extern 
void dgemm_( const char *transa, const char *transb,
             const IntegerType *m, const IntegerType *n, const IntegerType *k,
             const double *alpha,
             const double *A, const IntegerType *lda,
             const double *B, const IntegerType *ldb,
             const double *beta,
                   double *C, const IntegerType *ldc );

extern
void ccopy_( const IntegerType *n, 
             const float _Complex *x, const IntegerType *incx,
                   float _Complex *y, const IntegerType *incy );

extern
void zcopy_( const IntegerType *n, 
             const std::complex<double> *x, const IntegerType *incx,
                   std::complex<double> *y, const IntegerType *incy );
extern
void scopy_( const IntegerType *n, 
             const float *x, const IntegerType *incx,
                   float *y, const IntegerType *incy );
extern
void dcopy_( const IntegerType *n, 
             const double *x, const IntegerType *incx,
                   double *y, const IntegerType *incy );





extern
void clacpy_( const char *uplo,
              const IntegerType *m, const IntegerType *n,
              const float _Complex *A, const IntegerType *lda,
                    float _Complex *B, const IntegerType *ldb );
extern
void zlacpy_( const char *uplo,
              const IntegerType *m, const IntegerType *n,
              const std::complex<double> *A, const IntegerType *lda,
                    std::complex<double> *B, const IntegerType *ldb );
extern
void slacpy_( const char *uplo,
              const IntegerType *m, const IntegerType *n,
              const float *A, const IntegerType *lda,
                    float *B, const IntegerType *ldb );
extern
void dlacpy_( const char *uplo,
              const IntegerType *m, const IntegerType *n,
              const double *A, const IntegerType *lda,
                    double *B, const IntegerType *ldb );





#ifdef __cplusplus
}
#endif




/*
 -----------------------------
 polymorphism supported in C++
 -----------------------------
 */
#ifdef __cpluscplus

  static 
  void Xlacpy_( char *uplo, IntegerType *m, IntegerType *n, 
                           double *A, IntegerType *lda, 
                           double *B, IntegerType *ldb) {
        dlacpy_( uplo, m, n, A, lda, B, ldb );
  }
  
  static 
  void Xlacpy_( char *uplo, IntegerType *m, IntegerType *n, 
                           float *A, IntegerType *lda, 
                           float *B, IntegerType *ldb) {
        slacpy_( uplo, m, n, A, lda, B, ldb );
  }
  
  static 
  void Xlacpy_( char *uplo, IntegerType *m, IntegerType *n, 
                           std::complex<double> *A, IntegerType *lda, 
                           std::complex<double> *B, IntegerType *ldb) {
        zlacpy_( uplo, m, n, A, lda, B, ldb );
  }
  
  static 
  void Xlacpy_( char *uplo, IntegerType *m, IntegerType *n, 
                           _Complex *A, IntegerType *lda, 
                           _Complex *B, IntegerType *ldb) {
        clacpy_( uplo, m, n, A, lda, B, ldb );
  }
#endif

/*
 -----------------------------
 polymorphism supported in C++
 -----------------------------
 */
#ifdef __cpluscplus

static 
void Xgemm_( char *transA, char *transB,
           IntegerType *m, IntegerType *n, IntegerType *k,
           double *alpha,  double *A, IntegerType *lda,
                           double *B, IntegerType *ldb,
           double *beta,   double *C, IntegerType *ldc) {
   dgemm_( transA, transB,
           m, n, k, 
           alpha,  A, lda,
                   B, ldb,
           beta,   C, ldc);
}


static 
void Xgemm_( char *transA, char *transB,
           IntegerType *m, IntegerType *n, IntegerType *k,
           float *alpha,  float *A, IntegerType *lda,
                          float *B, IntegerType *ldb,
           float *beta,   float *C, IntegerType *ldc) {
   sgemm_( transA, transB,
           m, n, k, 
           alpha,  A, lda,
                   B, ldb,
           beta,   C, ldc);
}

static 
void Xgemm_( char *transA, char *transB,
           IntegerType *m, IntegerType *n, IntegerType *k,
           _Complex *alpha,  _Complex *A, IntegerType *lda,
                            _Complex *B, IntegerType *ldb,
           _Complex *beta,   _Complex *C, IntegerType *ldc) {
   cgemm_( transA, transB,
           m, n, k, 
           alpha,  A, lda,
                   B, ldb,
           beta,   C, ldc);
}

static 
void Xgemm_( char *transA, char *transB,
           IntegerType *m, IntegerType *n, IntegerType *k,
           std::complex<double> *alpha,  std::complex<double> *A, IntegerType *lda,
                                   std::complex<double> *B, IntegerType *ldb,
           std::complex<double> *beta,   std::complex<double> *C, IntegerType *ldc) {
   zgemm_( transA, transB,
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
#ifdef __cpluscplus

static 
void Xcopy_( IntegerType *n, double *X, IntegerType *incX, double *Y, IntegerType *incY) {
      dcopy_( n, X, incX, Y, incY);
}

static 
void Xcopy_( IntegerType *n, float *X, IntegerType *incX, float *Y, IntegerType *incY) {
      scopy_( n, X, incX, Y, incY);
}

static 
void Xcopy_( IntegerType *n, std::complex<double> *X, IntegerType *incX, std::complex<double> *Y, IntegerType *incY) {
      zcopy_( n, X, incX, Y, incY);
}

static 
void Xcopy_( IntegerType *n,  _Complex *X, IntegerType *incX,  _Complex *Y, IntegerType *incY) {
      ccopy_( n, X, incX, Y, incY);
}
#else

  /*
   * --------------
   * simple C99 way 
   * --------------
   */
   
  #if defined(USE_COMPLEX_Z)

    #define Xcopy_  zcopy_
    #define Xlacpy_ zlacpy_
    #define Xgemm_  zgemm_

  #elif defined(USE_COMPLEX_C)

    #define Xcopy_  ccopy_
    #define Xlacpy_ clacpy_
    #define Xgemm_  cgemm_

  #elif defined(USE_FLOAT)

    #define Xcopy_ scopy_
    #define Xlacpy_ slacpy_
    #define Xgemm_ sgemm_

  #else
  
    #define Xcopy_ dcopy_
    #define Xlacpy_ dlacpy_
    #define Xgemm_ dgemm_

  #endif


#endif

#endif
