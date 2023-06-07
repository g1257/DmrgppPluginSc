#ifndef DMRG_TYPES_H
#define DMRG_TYPES_H

typedef int IntegerType;

#if defined(USE_COMPLEX_Z)

   #include <complex.h>
   typedef std::complex<double> MYTYPE;
   typedef int IntegerType;
  #if defined(__cplusplus)
     #define makeFloat(zr,zi)  ((FpType) { (zr), (zi) })
  #else
     #define makeFloat(zr,zi)  ((FpType) ((zr) + I * (zi)))
  #endif

#else

   typedef double MYTYPE;
   #define makeFloat(zr,zi)  ((FpType) (zr))

#endif

#endif
