#include <assert.h>

#include "setup_vbatch.h"
#include "dmrg_vbatch.h"


void unsetup_vbatch( 
                     long **p_left_patch_start,
                     long **p_right_patch_start,
                     long **p_xy_patch_start 

                     double **Abatch_, 
                     double **Bbatch_, 
                    ) 
{
  assert( Abatch_ != NULL );
  assert( Bbatch_ != NULL );

  assert( p_left_patch_start != NULL );
  assert( p_right_patch_start != NULL );
  assert( p_xy_patch_start != NULL );

  if (*Abatch_ != NULL ) {
     dmrg_free( *Abatch_ );
     *Abatch_ = NULL;
     };

  if (*Bbatch_ != NULL ) {
     dmrg_free( *Bbatch_ );
     *Bbatch_ = NULL;
     };


  if (*p_left_patch_start != NULL ) {
     free( *p_left_patch_start );
     *p_left_patch_start = NULL;
     };

  if (*p_right_patch_start != NULL ) {
     free( *p_right_patch_start );
     *p_right_patch_start = NULL;
     };

  if (*p_xy_patch_start != NULL ) {
     free( *p_xy_patch_start );
     *p_xy_patch_start = NULL;
     };
}

