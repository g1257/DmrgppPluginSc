#include "setup_vbatch.h"

#include <assert.h>

void unsetup_vbatch( double **Abatch_, double **Bbatch_ ) 
{
  assert( Abatch_ != NULL );
  assert( Bbatch_ != NULL );

  if (*Abatch_ != NULL ) {
     free( *Abatch_ );
     *Abatch_ = NULL;
     };

  if (*Bbatch_ != NULL ) {
     free( *Bbatch_ );
     *Bbatch_ = NULL;
     };
}

