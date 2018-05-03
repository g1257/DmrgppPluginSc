#include <stdlib.h>
#include "dmrg_vbatch.h"

#ifdef USE_MAGMA
#include "cuda.h"
#include "cuda_runtime.h"
#endif

int dmrg_is_managed( const void *ptr )
{
  const int false = (0 == 1);
  int is_managed = false;
 
#ifdef USE_MAGMA
  struct cudaPointerAttributes attribute;
  cudaError_t ierr = cudaPointerGetAttributes( &attribute, ptr );

  is_managed = (ierr == cudaSuccess) && attribute.isManaged;
#endif
  return( is_managed );
}
  
void dmrg_memcpy(void *dest, const void *src, size_t count)
{
#ifdef USE_MAGMA
  cudaError_t istat = cudaMemcpy( dest, src, count, cudaMemcpyDefault );
  if (istat != cudaSuccess) {
    fprintf(stderr,"dmrg_memcpy: %s\n", cudaGetErrorString(istat));
    };
  assert( istat == cudaSuccess );
#else
  memcpy( dest, src, count );
#endif
}

void *dmrg_malloc(const size_t alloc_size )
{
void *ptr = NULL;
#ifdef USE_MAGMA
   {
   const unsigned int flags = cudaMemAttachGlobal;
   const size_t nbytes = (alloc_size > 0) ? alloc_size : 1;
   cudaError_t ierr = cudaMallocManaged(  &ptr, nbytes, flags );
   int isok = (ierr == cudaSuccess );
   if (!isok) {
      fprintf(stderr,"dmrg_malloc: CUDA ERROR %s\n", cudaGetErrorString(ierr) );


      if (ierr == cudaErrorMemoryAllocation) {
         fprintf(stderr,"dmrg_malloc:cudaErrorMemoryAllocation, alloc_size=%ld\n",alloc_size);
         }
      else if (ierr == cudaErrorNotSupported) {
         fprintf(stderr,"dmrg_malloc:cudaErrorNotSupported, alloc_size=%ld\n",alloc_size);
         }
      else if (ierr == cudaErrorInvalidValue) {
         fprintf(stderr,"dmrg_malloc:cudaErrorInvalidValue, alloc_size=%ld\n",alloc_size);
         };
     };

   assert( ierr == cudaSuccess );
   }
#else
   ptr = (void *) malloc( alloc_size );
#endif
  assert( ptr != 0 );
  return (ptr);
}

void dmrg_free( void *ptr )
{
#ifdef USE_MAGMA
  {
  

  cudaError_t ierr = cudaFree( ptr );
  int isok = (ierr == cudaSuccess);
  if (!isok) {
   fprintf(stderr,"dmrg_free: CUDA ERROR %s\n", cudaGetErrorString(ierr) );

   if (ierr == cudaErrorInvalidDevicePointer) {
    fprintf(stderr,"dmrg_free: cudaErrorInvalidDevicePointer \n");
    }
   else if (ierr == cudaErrorIllegalAddress) {
    fprintf(stderr,"dmrg_free: cudaErrorIllegalAddress \n");
    }
   else if (ierr == cudaErrorInitializationError) {
    fprintf(stderr,"dmrg_free: cudaErrorInitializationError \n");
    };
  };
    
  assert( ierr == cudaSuccess );
   

  };
#else
  free( ptr );
#endif
}
