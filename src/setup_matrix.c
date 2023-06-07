#include <stdlib.h>
#include <assert.h>

#include "dmrg_types.h"
#include "setup_matrix.h"

int f1(const IntegerType& ipatch,
        const IntegerType& jpatch,
        const IntegerType& ioperator,
        const IntegerType& nrow_Abatch,
        const IntegerType& ncol_Abatch);

int f2(const IntegerType& ipatch,
        const IntegerType& jpatch,
        const IntegerType& ioperator,
        const IntegerType& npatches);

int f3(const IntegerType& ipatch,
        const IntegerType& jpatch,
        const IntegerType& ioperator,
        const IntegerType& npatches);

void setup_matrix( const IntegerType noperator, 
                   const IntegerType npatches,
                   const IntegerType left_patch_size_[],
                   FpType ***p_Amatrix_, 
		   IntegerType **p_ld_Amatrix_ )
{
   IntegerType ioperator = 0;
   IntegerType ipatch = 0;
   IntegerType jpatch = 0;
   IntegerType total_left_size = 0;

   IntegerType *left_patch_start_ = new IntegerType[npatches+1];
   
   IntegerType istart = 1;
   for(ipatch=1; ipatch <= npatches; ipatch++) {
      total_left_size += left_patch_size_[ipatch-1];

      left_patch_start_[ipatch-1] = istart;
      istart += left_patch_size_[ipatch-1];
      };

   IntegerType nrow_Abatch = total_left_size;
   IntegerType ncol_Abatch = total_left_size;
   

   FpType *Abatch = new FpType[nrow_Abatch*ncol_Abatch*noperator];

   IntegerType *ld_Amatrix_ = new IntegerType[npatches*npatches*noperator];

   FpType **Amatrix_ = new FpType*[npatches*npatches*noperator];

   for(ioperator=1; ioperator <= noperator; ioperator++) {
   for(jpatch=1; jpatch <= npatches; jpatch++) {
   for(ipatch=1; ipatch <= npatches; ipatch++) {

      FpType *Amat_ = &(Abatch[f1(ipatch,jpatch,ioperator,nrow_Abatch,ncol_Abatch)]);

      IntegerType ia_start = left_patch_start_[ipatch-1];
      IntegerType ja_start = left_patch_start_[jpatch-1];

      IntegerType nrow = left_patch_size_[ipatch-1];
      IntegerType ncol = left_patch_size_[jpatch-1];
      IntegerType ld_Amat = nrow;

      ld_Amatrix_[f3(ipatch, jpatch, ioperator, npatches)] = left_patch_size_[ipatch-1];
      Amatrix_[f2(ipatch, jpatch, ioperator, npatches)] = Amat_;


      IntegerType i=0;
      IntegerType j=0;
      for(j=1; j <= ncol; j++) {
      for(i=1; i <= nrow; i++) {
         IntegerType ia = (ia_start-1) + i;
         IntegerType ja = (ja_start-1) + j;
         double dval = (ia  + (ja-1)*total_left_size); 
         dval += ( (double) (ioperator-1)) *
                 ( (double) total_left_size) *
                 ( (double) total_left_size);
	   Amat_[ ((i)-1) + ((j)-1)*ld_Amat] = makeFloat(dval,-dval);
         };
         };
     

      
      };
      };
      };

   delete[] left_patch_start_;

   *p_Amatrix_ = Amatrix_;
   *p_ld_Amatrix_ = ld_Amatrix_;
}


int f1(const IntegerType& ipatch, 
	const IntegerType& jpatch, 
	const IntegerType& ioperator,
	const IntegerType& nrow_Abatch, 
	const IntegerType& ncol_Abatch) 
{
  int myint = (((ipatch)-1)+((jpatch)-1)*nrow_Abatch) + ((long)((ioperator)-1)*(nrow_Abatch) * (ncol_Abatch));
  return myint;
}

int f2(const IntegerType& ipatch,
	const IntegerType& jpatch,
	const IntegerType& ioperator,
	const IntegerType& npatches) 
{
  int myint = (((ipatch)-1) + ((jpatch)-1)*npatches) + ((ioperator)-1)*( npatches ) *(npatches);
  return myint;
}

int f3(const IntegerType& ipatch,
	const IntegerType& jpatch,
	const IntegerType& ioperator,
	const IntegerType& npatches) 
{
  int myint = (((ipatch)-1) + ((jpatch)-1)*npatches) + ((ioperator)-1)*( npatches ) *(npatches);
  return myint;
}

