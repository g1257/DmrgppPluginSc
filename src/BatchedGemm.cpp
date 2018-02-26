#include "dmrg_vbatch.h"
#include "setup_vbatch.h"
#include "setup_sparse_batch.h"

#include "BatchedGemm.h"

BatchedGemm<FpType>::BatchedGemm(int noperator,
                                 int npatches,
                                 int *left_patch_size,
                                 int *right_patch_size,
                                 FpType **Amatrix,
                                 int *ld_Amatrix,
                                 FpType **Bmatrix,
                                 int *ld_Bmatrix)
{
  
        if (!is_initialized) {
            dmrg_init();

            const int ltrue = (1 == 1 );
            is_initialized = ltrue;
            };

	noperator_ = noperator;
	npatches_ = npatches;

	Abatch_ = 0; ld_Abatch_ = 0;

	Bbatch_ = 0; ld_Bbatch_ = 0;

	left_patch_start_ = 0;
	right_patch_start_ = 0;
	xy_patch_start_ = 0;


        if (use_sparse) {
          nC_ =  0;
          gAbatch_ = 0;
          gBbatch_ = 0;
          ld_gAbatch_ = 0;
          ld_gBbatch_ = 0;


          setup_sparse_batch( 
                   noperator,
                   npatches,

                   /*
                    ----------
                    intent(in)
                    ----------
                    */
                   left_patch_size,
                   right_patch_size,

                   Amatrix, ld_Amatrix,
                   Bmatrix, ld_Bmatrix,

                   /*
                    -----------
                    intent(out)
                    -----------
                    */

	              &left_patch_start_,
	              &right_patch_start_,
	              &xy_patch_start_,

                      &nC_,
                      &gAbatch_, &ld_gAbatch_,
                      &gBbatch_, &ld_gBbatch_

                    );

          }
        else {
	  setup_vbatch( 
                      noperator,
	              npatches,
	              left_patch_size,
	              right_patch_size,

	              &left_patch_start_,
	              &right_patch_start_,
	              &xy_patch_start_,

	              &Abatch_, &ld_Abatch_,
	              &Bbatch_, &ld_Bbatch_,

	              Amatrix, ld_Amatrix,
	              Bmatrix, ld_Bmatrix);
          };
}

BatchedGemm<FpType>::~BatchedGemm() {

   if (use_sparse) {
       unsetup_sparse_batch( 
                       &left_patch_start_,
	               &right_patch_start_,
	               &xy_patch_start_,
                     
                       &nC_,
                       &gAbatch_, &ld_gAbatch_,
                       &gBbatch_, &ld_gBbatch_
                     );
     }
   else  {
	unsetup_vbatch(
                       &left_patch_start_,
	               &right_patch_start_,
	               &xy_patch_start_,
	               &Abatch_,
	               &Bbatch_
                       );
    };


}

void BatchedGemm<FpType>::apply_Htarget(FpType *vin, FpType *vout)
{
   if (use_sparse) {
       apply_Htarget_sparse( 
                             noperator_,
	                     npatches_,
	                     left_patch_start_,
	                     right_patch_start_,
	                     xy_patch_start_,

                             nC_,
                             gAbatch_, ld_gAbatch_,
                             gBbatch_, ld_gBbatch_,

                             vin,
                             vout
                             );

       }
   else {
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
      };

}
