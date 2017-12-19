#ifndef DMRG_LAPACK_H
#define DMRG_LAPACK_H 1

#include <complex.h>


#ifdef __cplusplus
extern "C" {
#endif

extern
void zgemm_( const char *transa, const char *transb,
             const int *m, const int *n, const int *k,
             const double _Complex *alpha,
             const double _Complex *A, const int *lda,
             const double _Complex *B, const int *ldb,
             const double _Complex *beta,
                   double _Complex *C, const int *ldc );
extern
void cgemm_( const char *transa, const char *transb,
             const int *m, const int *n, const int *k,
             const float _Complex *alpha,
             const float _Complex *A, const int *lda,
             const float _Complex *B, const int *ldb,
             const float _Complex *beta,
                   float _Complex *C, const int *ldc );

extern 
void sgemm_( const char *transa, const char *transb,
             const int *m, const int *n, const int *k,
             const float *alpha,
             const float *A, const int *lda,
             const float *B, const int *ldb,
             const float *beta,
                   float *C, const int *ldc );
extern 
void dgemm_( const char *transa, const char *transb,
             const int *m, const int *n, const int *k,
             const double *alpha,
             const double *A, const int *lda,
             const double *B, const int *ldb,
             const double *beta,
                   double *C, const int *ldc );

extern
void ccopy_( const int *n, 
             const float _Complex *x, const int *incx,
                   float _Complex *y, const int *incy );

extern
void zcopy_( const int *n, 
             const double _Complex *x, const int *incx,
                   double _Complex *y, const int *incy );
extern
void scopy_( const int *n, 
             const float *x, const int *incx,
                   float *y, const int *incy );
extern
void dcopy_( const int *n, 
             const double *x, const int *incx,
                   double *y, const int *incy );





extern
void clacpy_( const char *uplo,
              const int *m, const int *n,
              const float _Complex *A, const int *lda,
                    float _Complex *B, const int *ldb );
extern
void zlacpy_( const char *uplo,
              const int *m, const int *n,
              const double _Complex *A, const int *lda,
                    double _Complex *B, const int *ldb );
extern
void slacpy_( const char *uplo,
              const int *m, const int *n,
              const float *A, const int *lda,
                    float *B, const int *ldb );
extern
void dlacpy_( const char *uplo,
              const int *m, const int *n,
              const double *A, const int *lda,
                    double *B, const int *ldb );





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
  void Xlacpy_( char *uplo, int *m, int *n, 
                           double *A, int *lda, 
                           double *B, int *ldb) {
        dlacpy_( uplo, m, n, A, lda, B, ldb );
  }
  
  static 
  void Xlacpy_( char *uplo, int *m, int *n, 
                           float *A, int *lda, 
                           float *B, int *ldb) {
        slacpy_( uplo, m, n, A, lda, B, ldb );
  }
  
  static 
  void Xlacpy_( char *uplo, int *m, int *n, 
                           double _Complex *A, int *lda, 
                           double _Complex *B, int *ldb) {
        zlacpy_( uplo, m, n, A, lda, B, ldb );
  }
  
  static 
  void Xlacpy_( char *uplo, int *m, int *n, 
                           _Complex *A, int *lda, 
                           _Complex *B, int *ldb) {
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
           int *m, int *n, int *k,
           double *alpha,  double *A, int *lda,
                           double *B, int *ldb,
           double *beta,   double *C, int *ldc) {
   dgemm_( transA, transB,
           m, n, k, 
           alpha,  A, lda,
                   B, ldb,
           beta,   C, ldc);
}


static 
void Xgemm_( char *transA, char *transB,
           int *m, int *n, int *k,
           float *alpha,  float *A, int *lda,
                          float *B, int *ldb,
           float *beta,   float *C, int *ldc) {
   sgemm_( transA, transB,
           m, n, k, 
           alpha,  A, lda,
                   B, ldb,
           beta,   C, ldc);
}

static 
void Xgemm_( char *transA, char *transB,
           int *m, int *n, int *k,
           _Complex *alpha,  _Complex *A, int *lda,
                            _Complex *B, int *ldb,
           _Complex *beta,   _Complex *C, int *ldc) {
   cgemm_( transA, transB,
           m, n, k, 
           alpha,  A, lda,
                   B, ldb,
           beta,   C, ldc);
}

static 
void Xgemm_( char *transA, char *transB,
           int *m, int *n, int *k,
           double _Complex *alpha,  double _Complex *A, int *lda,
                                   double _Complex *B, int *ldb,
           double _Complex *beta,   double _Complex *C, int *ldc) {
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
void Xcopy_( int *n, double *X, int *incX, double *Y, int *incY) {
      dcopy_( n, X, incX, Y, incY);
}

static 
void Xcopy_( int *n, float *X, int *incX, float *Y, int *incY) {
      scopy_( n, X, incX, Y, incY);
}

static 
void Xcopy_( int *n, double _Complex *X, int *incX, double _Complex *Y, int *incY) {
      zcopy_( n, X, incX, Y, incY);
}

static 
void Xcopy_( int *n,  _Complex *X, int *incX,  _Complex *Y, int *incY) {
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
