#ifndef  DMRGPPPLUGINSC_H
#define  DMRGPPPLUGINSC_H 1
#include <stdexcept>

#include "dmrg_types.h"
#include "estimate_work.h"

template<typename T>
class BatchedGemm {

public:

	BatchedGemm(IntegerType noperator,
	            IntegerType npatches,
	            IntegerType *left_patch_size,
	            IntegerType *right_patch_size,
	            T **Amatrix, IntegerType *ld_Amatrix,
	            T **Bmatrix, IntegerType *ld_Bmatrix)
	{
		//	std::string s = std::type_info<T>;
		throw std::runtime_error("PluginSc does not support your compiled type\n");
	}

	void apply_Htarget(T* vin,  T* vout )
	{
		throw std::runtime_error("PluginSc does not support your compiled type\n");
	}

	~BatchedGemm(){}
	
private:

	BatchedGemm(const BatchedGemm&);

	BatchedGemm& operator=(const BatchedGemm&);
};

template<>
class BatchedGemm<FpType> {

private:

//	static const bool use_sparse =  true;

	IntegerType *left_patch_start_;
	IntegerType *right_patch_start_;
	IntegerType *xy_patch_start_;

	FpType *Abatch_; IntegerType ld_Abatch_;
	FpType *Bbatch_; IntegerType ld_Bbatch_;

	IntegerType noperator_;
	IntegerType npatches_;

	IntegerType *nC_;
	FpType **gAbatch_;
	FpType **gBbatch_;
	IntegerType *ld_gAbatch_;
	IntegerType *ld_gBbatch_;

	BatchedGemm(const BatchedGemm<FpType>&);

	BatchedGemm& operator=(const BatchedGemm<FpType>&);

public:

	BatchedGemm(IntegerType noperator,
	            IntegerType npatches,
	            IntegerType *left_patch_size,
	            IntegerType *right_patch_size,
	            FpType **Amatrix, IntegerType *ld_Amatrix,
	            FpType **Bmatrix, IntegerType *ld_Bmatrix);

	~BatchedGemm();

	void apply_Htarget( FpType *vin,  FpType *vout );
};







#endif
