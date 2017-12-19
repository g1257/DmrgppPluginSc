#ifndef DMRG_TYPES_H
#define DMRG_TYPES_H 1

typedef long int IntegerType;

#if defined(USE_COMPLEX_Z)

   #include <complex.h>
   typedef double _Complex FpType;

#elif defined(USE_COMPLEX_C)
   #include <complex.h>
   typedef float _Complex FpType;

#elif defined(USE_FLOAT)

   typedef float FpType;

#else

   typedef double FpType;

#endif




#endif
