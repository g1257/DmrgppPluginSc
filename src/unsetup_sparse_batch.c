#include <stdlib.h>
#include <stdio.h>
#include <assert.h>
#include <complex.h>

#include "dmrg_vbatch.h"
#include "setup_sparse_batch.h"

void unsetup_sparse_batch( 
        IntegerType **p_left_patch_start,
        IntegerType **p_right_patch_start,
        IntegerType **p_xy_patch_start,

        IntegerType **pnC,
        FpType ***pgAbatch, IntegerType **pld_gAbatch,
        FpType ***pgBbatch, IntegerType **pld_gBbatch

        )
{

	assert( pnC != NULL );
	assert( pgAbatch != NULL );
	assert( pgBbatch != NULL );
	assert( pld_gAbatch != NULL );
	assert( pld_gBbatch != NULL );

	FpType **gAbatch = *pgAbatch;
	FpType **gBbatch = *pgBbatch;

	/*
  ------------------------------------
  Note all memory for each gAbatch{ipatch} was
  allocated from the same larger block
  ------------------------------------

*/

	FpType *pAmem = gAbatch[0];
	FpType *pBmem = gBbatch[0];
	assert( pAmem != NULL );
	assert( pBmem != NULL );

//	dmrg_free( pAmem );
//	dmrg_free( pBmem );

	delete[] pAmem;
	delete[] pBmem;

//	free(gAbatch);
//	free(gBbatch);

	delete[] gAbatch;
	delete[] gBbatch;

	IntegerType *ld_gAbatch = *pld_gAbatch;
	IntegerType *ld_gBbatch = *pld_gBbatch;
	IntegerType *nC_ =  *pnC;

	*pld_gAbatch = NULL;
	*pld_gBbatch = NULL;
	*pnC = NULL;

	assert( ld_gAbatch != NULL );
	assert( ld_gBbatch != NULL );
	assert(  nC_ != NULL);
/*
	free( ld_gAbatch );
	free( ld_gBbatch );
	free( nC_ );
*/
	delete[] ld_gAbatch;
	delete[] ld_gBbatch;
	delete[] nC_;



	if (*p_left_patch_start != NULL ) {
		IntegerType *left_patch_start = *p_left_patch_start;
		delete[] left_patch_start;
		//free( *p_left_patch_start );
		*p_left_patch_start = NULL;
	};

	if (*p_right_patch_start != NULL ) {
		IntegerType *right_patch_start = *p_right_patch_start;
		delete[] right_patch_start;
		//free( *p_right_patch_start );
		*p_right_patch_start = NULL;
	};

	if (*p_xy_patch_start != NULL ) {
		IntegerType *xy_patch_start = *p_xy_patch_start;
		delete[] xy_patch_start;
		//free( *p_xy_patch_start );
		*p_xy_patch_start = NULL;
	};

}
