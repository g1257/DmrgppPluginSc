#include "BatchedGemm.h"

int main() {
    	
    typedef std::complex<double> MYTYPE;	
    typedef PsimagLite::Vector<SizeType>::Type VectorSizeType;

    SizeType noperator = 3;
    SizeType npatches = 1;
    VectorSizeType left_patch_size(npatches,1);
    VectorSizeType right_patch_size(npatches,1);
    std::vector<MYTYPE*> Amatrix(npatches*noperator,nullptr);
    VectorSizeType ld_Amatrix(npatches*noperator,0);
    std::vector<MYTYPE*> Bmatrix(npatches*noperator,nullptr);
    VectorSizeType ld_Bmatrix(npatches*noperator,0);
    BatchedGemm<MYTYPE> Bbb(noperator,npatches,left_patch_size,right_patch_size,Amatrix,ld_Amatrix,Bmatrix,ld_Bmatrix);

}

