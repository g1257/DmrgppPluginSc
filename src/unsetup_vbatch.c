#include <assert.h>

#include "setup_vbatch.h"
#include "dmrg_vbatch.h"


void unsetup_vbatch( double **Abatch_, double **Bbatch_ ) 
{
  assert( Abatch_ != NULL );
  assert( Bbatch_ != NULL );

  if (*Abatch_ != NULL ) {
     dmrg_free( *Abatch_ );
     *Abatch_ = NULL;
     };

  if (*Bbatch_ != NULL ) {
     dmrg_free( *Bbatch_ );
     *Bbatch_ = NULL;
     };
}

