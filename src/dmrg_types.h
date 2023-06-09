#ifndef DMRG_TYPES_H
#define DMRG_TYPES_H


#if defined(USE_COMPLEX_Z)

   #include <complex.h>

   typedef std::complex<double> MYTYPE;
   typedef int IntegerType;

#else

   typedef double MYTYPE;

#endif

#endif
