#ifndef DMRG_TYPES_H
#define DMRG_TYPES_H 1

typedef int IntegerType;

#if defined(USE_COMPLEX_Z)

   #include <complex.h>
//   typedef std::complex<double> FpType;
   typedef std::complex<double> FpType;

  #if defined(__cplusplus)
     #define makeFloat(zr,zi)  ((FpType) { (zr), (zi) })
  #else
     #define makeFloat(zr,zi)  ((FpType) ((zr) + I * (zi)))
  #endif

  

#elif defined(USE_COMPLEX_C)
   #include <complex.h>
   typedef float _Complex FpType;

  #if defined(__cplusplus)
     #define makeFloat(zr,zi)  ((FpType) { (zr), (zi) })
  #else
     #define makeFloat(zr,zi)  ((FpType) ((zr) + I * (zi)))
  #endif


#elif defined(USE_FLOAT)

   typedef float FpType;

   #define makeFloat(zr,zi)  ((FpType) (zr))

#else

   typedef double FpType;

   #define makeFloat(zr,zi)  ((FpType) (zr))
#endif




#endif
