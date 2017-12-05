#ifndef DMRG_PBLAS_H
#define DMRG_PBLAS_H

#include "dmrg_blacs.h"


static const int DTYPE_=1-1;
static const int CTXT_=2-1;
static const int M_=3-1;
static const int N_=4-1;
static const int MB_=5-1;
static const int NB_=6-1;
static const int RSRC_=7-1;
static const int CSRC_=8-1;
static const int LLD_=9-1;
static const int DLEN_=9;



typedef int  desc_t[DLEN_];



#ifdef __cplusplus
extern "C" {
#endif

extern
void pdcopy_( int *n,
              double *X, int *ix, int *jx, int *descX, int *incx,
              double *Y, int *iy, int *jy, int *descY, int *incy );

extern
void pdgeadd_( char *trans, int *m, int *n, 
               double *alpha, double *A, int *ia, int *ja, int *descA,
               double *beta,  double *C, int *ic, int *jc, int *descC );

extern
void pdgemm_( char *transA, char *transB,
              int *m, int *n, int *k,
              double *alpha,  double *A, int *ia, int *ja, int *descA,
                              double *B, int *ib, int *jb, int *descB,
              double *beta,   double *C, int *ic, int *jc, int *descC );

extern
void descinit_(  int *desc, int *m, int *n, int *mb, int *nb,
                 int *irsrc, int *icsrc, int *ictxt, int *lld, int *info );


extern
void infog2l_( int *grindx, int *gcindx, int *desc,
               int *nprow, int *npcol,   int *myrow, int *mycol,
               int *lrindx, int *lcindx, int *rsrc, int *csrc );

extern
int indxg2l_( int *indxglob, int *nb, int *iproc, int *isrcproc, int *nprocs);

extern
int indxg2p_( int *indxglob, int *nb, int *iproc, int *isrcproc, int *nprocs );

extern
int numroc_( int *n, int *nb, int *iproc, int *isrcproc, int *nprocs );

extern
int indxl2g_( int *indxloc, int *nb, int *iproc, int *isrcproc, int *nprocs );

#ifdef __cplusplus
}
#endif

static void Cpdcopy( int n,
                     double *X, int ix, int jx, desc_t descX, int incx,
                     double *Y, int iy, int jy, desc_t descY, int incy )
{
   pdcopy_( &n, &(X[0]), &ix, &jx, &(descX[0]), &incx,
                &(Y[0]), &iy, &jy, &(descY[0]), &incy );
}

static void Cdescinit( int *desc, int m, int n, int mb, int nb, 
                       int irsrc, int icsrc, int ictxt, int lld, int *info )
{
   descinit_( &(desc[0]), &m, &n, &mb, &nb,
                          &irsrc, &icsrc, &ictxt, &lld, info );
}

static int Cnumroc( int n, int nb, int iproc, int isrcproc, int nprocs )
{
  return( numroc_( &n, &nb, &iproc, &isrcproc, &nprocs ) );
}

#endif
