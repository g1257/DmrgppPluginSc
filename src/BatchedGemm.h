#ifndef  DMRGPPPLUGINSC_H
#define  DMRGPPPLUGINSC_H 1

#include <complex>


template<typename FpType>
class BatchedGemm {

private:

typedef long int IntegerType;

IntegerType *left_patch_start;
IntegerType *right_patch_start;
IntegerType *xy_patch_start;
  
FpType *Abatch_;
FpType *Bbatch_;

int noperator_;
int npatches_;
  
public:

BatchedGemm( int noperator, 
             int npatches, 
             int *left_patch_size, 
             int *right_patch_size,
             FpType **Amatrix, int *ld_Amatrix,
             FpType **Bmatrix, int *ld_Bmatrix): 
                noperator_(noperator),
                npatches_(npatches),
                left_patch_start(nullptr), 
                right_patch_start(nullptr), 
                xy_patch_start(nullptr);

~BatchedGemm(); 

void apply_Htarget( Fptype *vin,  Fptype *vout );
}

  
      




#endif
