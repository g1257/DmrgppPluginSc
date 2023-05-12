#ifndef SETUP_MATRIX_H
#define SETUP_MATRIX_H 1

#include "dmrg_types.h"

#ifdef _cplusplus
extern "C" {
#endif

extern 
void setup_matrix( const IntegerType noperator,
                     const IntegerType npatches,
                     const IntegerType left_patch_size_[],
                     FpType ***p_Amatrix,
                     IntegerType **p_ld_matrix );


#ifdef _cplusplus
}
#endif

#endif
                   
