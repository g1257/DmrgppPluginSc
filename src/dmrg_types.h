#ifndef DMRG_TYPES_H
#define DMRG_TYPES_H 1

#define USE_COMPLEX 1

#ifdef USE_COMPLEX

#include <complex.h>

typedef double _Complex FpType;

#else

typedef double FpType;
#endif



typedef long int IntegerType;

#endif
