#ifndef DMRG_LAPACK_H
#define DMRG_LAPACK_H 1

#ifdef __cplusplus
extern "C" {
#endif
extern
void zgemm_( const char *transa, const char *transb,
             const int *m, const int *n, const int *k,
             const double complex *alpha,
             const double complex *A, const int *lda,
             const double complex *B, const int *ldb,
             const double complex *beta,
                   double complex *C, const int *ldc );
extern
void cgemm_( const char *transa, const char *transb,
             const int *m, const int *n, const int *k,
             const float complex *alpha,
             const float complex *A, const int *lda,
             const float complex *B, const int *ldb,
             const float complex *beta,
                   float complex *C, const int *ldc );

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
             const float complex *x, const int *incx,
                   float complex *y, const int *incy );

extern
void zcopy_( const int *n, 
             const double complex *x, const int *incx,
                   double complex *y, const int *incy );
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
              const float complex *A, const int *lda,
                    float complex *B, const int *ldb );
extern
void zlacpy_( const char *uplo,
              const int *m, const int *n,
              const double complex *A, const int *lda,
                    double complex *B, const int *ldb );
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

#end
