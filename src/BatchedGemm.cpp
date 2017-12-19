#include "BatchedGemm.h"

#include "dmrg_vbatch.h"
#include "setup_vbatch.h"

inline
BatchedGemm<FpType>::BatchedGemm(
             int noperator,
             int npatches,
             int *left_patch_size,
             int *right_patch_size,
             FpType **Amatrix, int *ld_Amatrix,
             FpType **Bmatrix, int *ld_Bmatrix) {

    noperator_ = noperator;
    npatches_ = npatches;

    Abatch_ = 0; ld_Abatch_ = 0;

    Bbatch_ = 0; ld_Bbatch_ = 0;

    left_patch_start_ = 0;
    right_patch_start_ = 0;
    xy_patch_start_ = 0;

    setup_vbatch(  noperator,
                   npatches,
                   left_patch_size,
                   right_patch_size,

                   &left_patch_start_,
                   &right_patch_start_,
                   &xy_patch_start_,

                   &Abatch_, &ld_Abatch_,
                   &Bbatch_, &ld_Bbatch_,

                   Amatrix, ld_Amatrix,
                   Bmatrix, ld_Bmatrix
                  );
}
    
inline
BatchedGemm<FpType>::~BatchedGemm() {

  unsetup_vbatch(
                  &left_patch_start_,
                  &right_patch_start_,
                  &xy_patch_start_,
                  &Abatch_,
                  &Bbatch_
                );


}
     
inline
void BatchedGemm<FpType>::apply_Htarget( FpType *vin, FpType *vout ) {


   apply_Htarget_vbatch(
                    noperator_,
                    npatches_,
                    left_patch_start_,
                    right_patch_start_,
                    xy_patch_start_,
                    Abatch_, ld_Abatch_,
                    Bbatch_, ld_Bbatch_,
                    vin,
                    vout);

}
