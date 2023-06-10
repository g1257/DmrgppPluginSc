#ifndef  DMRGPPPLUGINSC_H
#define  DMRGPPPLUGINSC_H

#include "Matrix.h"
#include "Vector.h"
#include "dmrg_types.h"

template<typename T>
class BatchedGemm {

	typedef int IntegerType;
	typedef std::vector<T> VectorType;
	typedef PsimagLite::Vector<SizeType>::Type VectorSizeType;
	typedef std::vector<T*> VectorPointerType;
	typedef PsimagLite::Vector<IntegerType>::Type VectorIntegerType;
	
public:

	BatchedGemm(SizeType noperator,
	            SizeType npatches,
	            VectorSizeType& left_patch_size,
	            VectorSizeType& right_patch_size,
	            std::vector<T*>& Amatrix,
	            VectorSizeType& ld_Amatrix,
	            std::vector<T*>& Bmatrix,
	            VectorSizeType& ld_Bmatrix);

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
	VectorIntegerType ld_gAbatch_;
	VectorIntegerType ld_gBbatch_;

	VectorPointerType gAbatch_;
	VectorPointerType gBbatch_;
	
};

#endif
