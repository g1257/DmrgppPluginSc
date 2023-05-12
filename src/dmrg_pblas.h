#ifndef DMRG_PBLAS_H
#define DMRG_PBLAS_H

#include "dmrg_blacs.h"


static const IntegerType DTYPE_=1-1;
static const IntegerType CTXT_=2-1;
static const IntegerType M_=3-1;
static const IntegerType N_=4-1;
static const IntegerType MB_=5-1;
static const IntegerType NB_=6-1;
static const IntegerType RSRC_=7-1;
static const IntegerType CSRC_=8-1;
static const IntegerType LLD_=9-1;
static const IntegerType DLEN_=9;



typedef IntegerType  desc_t[DLEN_];



#ifdef __cplusplus
extern "C" {
#endif

extern
void pdcopy_( IntegerType *n,
              double *X, IntegerType *ix, IntegerType *jx, IntegerType *descX, IntegerType *incx,
              double *Y, IntegerType *iy, IntegerType *jy, IntegerType *descY, IntegerType *incy );

extern
void pdgeadd_( char *trans, IntegerType *m, IntegerType *n, 
               double *alpha, double *A, IntegerType *ia, IntegerType *ja, IntegerType *descA,
               double *beta,  double *C, IntegerType *ic, IntegerType *jc, IntegerType *descC );

extern
void pdgemm_( char *transA, char *transB,
              IntegerType *m, IntegerType *n, IntegerType *k,
              double *alpha,  double *A, IntegerType *ia, IntegerType *ja, IntegerType *descA,
                              double *B, IntegerType *ib, IntegerType *jb, IntegerType *descB,
              double *beta,   double *C, IntegerType *ic, IntegerType *jc, IntegerType *descC );

extern
void descinit_(  IntegerType *desc, IntegerType *m, IntegerType *n, IntegerType *mb, IntegerType *nb,
                 IntegerType *irsrc, IntegerType *icsrc, IntegerType *ictxt, IntegerType *lld, IntegerType *info );


extern
void infog2l_( IntegerType *grindx, IntegerType *gcindx, IntegerType *desc,
               IntegerType *nprow, IntegerType *npcol,   IntegerType *myrow, IntegerType *mycol,
               IntegerType *lrindx, IntegerType *lcindx, IntegerType *rsrc, IntegerType *csrc );

extern
IntegerType indxg2l_( IntegerType *indxglob, IntegerType *nb, IntegerType *iproc, IntegerType *isrcproc, IntegerType *nprocs);

extern
IntegerType indxg2p_( IntegerType *indxglob, IntegerType *nb, IntegerType *iproc, IntegerType *isrcproc, IntegerType *nprocs );

extern
IntegerType numroc_( IntegerType *n, IntegerType *nb, IntegerType *iproc, IntegerType *isrcproc, IntegerType *nprocs );

extern
IntegerType indxl2g_( IntegerType *indxloc, IntegerType *nb, IntegerType *iproc, IntegerType *isrcproc, IntegerType *nprocs );

#ifdef __cplusplus
}
#endif

static void Cpdcopy( IntegerType n,
                     double *X, IntegerType ix, IntegerType jx, desc_t descX, IntegerType incx,
                     double *Y, IntegerType iy, IntegerType jy, desc_t descY, IntegerType incy )
{
   pdcopy_( &n, &(X[0]), &ix, &jx, &(descX[0]), &incx,
                &(Y[0]), &iy, &jy, &(descY[0]), &incy );
}

static void Cdescinit( IntegerType *desc, IntegerType m, IntegerType n, IntegerType mb, IntegerType nb, 
                       IntegerType irsrc, IntegerType icsrc, IntegerType ictxt, IntegerType lld, IntegerType *info )
{
   descinit_( &(desc[0]), &m, &n, &mb, &nb,
                          &irsrc, &icsrc, &ictxt, &lld, info );
}

static IntegerType Cnumroc( IntegerType n, IntegerType nb, IntegerType iproc, IntegerType isrcproc, IntegerType nprocs )
{
  return( numroc_( &n, &nb, &iproc, &isrcproc, &nprocs ) );
}

#endif
