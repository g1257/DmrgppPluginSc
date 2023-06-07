#ifndef  DMRGPPPLUGINSC_H
#define  DMRGPPPLUGINSC_H

#include "Matrix.h"
#include "Vector.h"
#include "dmrg_types.h"

template<typename T>
class BatchedGemm {

	typedef PsimagLite::Vector<SizeType>::Type VectorSizeType;
	typedef typename PsimagLite::Vector<T>::Type VectorType;
public:

	BatchedGemm(SizeType noperator,
	            SizeType npatches,
	            SizeType ld_Abatch,
	            SizeType ld_Bbatch,
	            T** Amatrix,
	            SizeType ld_Amatrix,
	            T** Bmatrix,
	            SizeType ld_Bmatrix);

	void apply_Htarget(T* vin,  T* vout);
		
private:

	BatchedGemm(const BatchedGemm<T>&);
	BatchedGemm& operator=(const BatchedGemm<T>&);

	SizeType noperator_;
	SizeType npatches_;
	SizeType ld_Abatch_;
	SizeType ld_Bbatch_;
	
	VectorType Abatch_;
	VectorType Bbatch_;
	VectorSizeType left_patch_start_;
	VectorSizeType right_patch_start_;
	VectorSizeType xy_patch_start_;
	
	VectorSizeType nC_;
	VectorSizeType ld_gAbatch_;
	VectorSizeType ld_gBbatch_;

	T** gAbatch_;
	T** gBbatch_;
	
};

#endif
