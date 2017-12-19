#ifndef  DMRGPPPLUGINSC_H
#define  DMRGPPPLUGINSC_H 1
#include <stdexcept>

#include "dmrg_types.h"

template<typename T>
class BatchedGemm {

public:

	BatchedGemm(int noperator,
	            int npatches,
	            int *left_patch_size,
	            int *right_patch_size,
	            T **Amatrix, int *ld_Amatrix,
	            T **Bmatrix, int *ld_Bmatrix)
	{
		throw std::runtime_error("PluginSc does not support complex\n");
	}

	void apply_Htarget(T* vin,  T* vout )
	{
		throw std::runtime_error("PluginSc does not support complex\n");
	}

private:

	BatchedGemm(const BatchedGemm&);

	BatchedGemm& operator=(const BatchedGemm&);
};

template<>
class BatchedGemm<FpType> {

private:


	IntegerType *left_patch_start_;
	IntegerType *right_patch_start_;
	IntegerType *xy_patch_start_;

	FpType *Abatch_; int ld_Abatch_;
	FpType *Bbatch_; int ld_Bbatch_;

	int noperator_;
	int npatches_;

	BatchedGemm(const BatchedGemm<FpType>&);

	BatchedGemm& operator=(const BatchedGemm<FpType>&);

public:

	BatchedGemm(int noperator,
	            int npatches,
	            int *left_patch_size,
	            int *right_patch_size,
	            FpType **Amatrix, int *ld_Amatrix,
	            FpType **Bmatrix, int *ld_Bmatrix);

	~BatchedGemm();

	void apply_Htarget( FpType *vin,  FpType *vout );
};



#include "BatchedGemm.cpp"




#endif
