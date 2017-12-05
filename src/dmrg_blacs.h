#ifndef DMRG_BLACS_H
#define DMRG_BLACS_H


#ifdef __cplusplus
extern "C" {
#endif


extern
void blacs_freebuf_( int *icontxt, int *wait );

extern
void blacs_gridexit_( int *icontxt );

extern
void blacs_abort( int *icontxt, int *errornum );

extern
void blacs_exit_( int *cont );


extern
void blacs_gridinit_( int *icontxt, char *order, int *nprow, int *npcol );


extern
void blacs_gridinfo_( int *icontxt, int *nprow, int *npcol, int *myrow, int *mycol );

extern
void blacs_barrier_( int *icontxt, char *scope );

extern
void blacs_abort( int *icontxt, int *errornum );

#ifdef __cplusplus
}
#endif

#endif
