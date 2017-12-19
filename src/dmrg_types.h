#ifndef DMRG_TYPES_H
#define DMRG_TYPES_H 1

typedef long int IntegerType;

#ifdef USE_COMPLEX

   #include <complex.h>
   typedef double _Complex FpType;

#else

   typedef double FpType;

#endif




#endif
