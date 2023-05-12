#ifndef DMRG_BLACS_H
#define DMRG_BLACS_H


#ifdef __cplusplus
extern "C" {
#endif


extern
void blacs_freebuf_( IntegerType *icontxt, IntegerType *wait );

extern
void blacs_gridexit_( IntegerType *icontxt );

extern
void blacs_abort( IntegerType *icontxt, IntegerType *errornum );

extern
void blacs_exit_( IntegerType *cont );


extern
void blacs_gridinit_( IntegerType *icontxt, char *order, IntegerType *nprow, IntegerType *npcol );


extern
void blacs_gridinfo_( IntegerType *icontxt, IntegerType *nprow, IntegerType *npcol, IntegerType *myrow, IntegerType *mycol );

extern
void blacs_barrier_( IntegerType *icontxt, char *scope );

extern
void blacs_abort( IntegerType *icontxt, IntegerType *errornum );

#ifdef __cplusplus
}
#endif

#endif
