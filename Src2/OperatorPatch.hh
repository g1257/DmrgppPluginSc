#ifndef DMRGHPC_OPERATORPATCH_HH
#define DMRGHPC_OPERATORPATCH_HH

#include "AllocatorCpu.h"
#include "Patches.hh"
#include "Vector.h"

namespace DmrgHpc
{

template <typename ComplexOrRealType> class OperatorPatch
{
	typedef PsimagLite::Vector<SizeType>::Type VectorSizeType;

      public:
	enum class DirectionEnum { LEFT, RIGHT };

	OperatorPatch(SizeType noperator, SizeType npatches,
		      const VectorSizeType &patch_size)
	{
		/*setup Abatch or Bbatch*/

		// Allocate vector [Tensor (k,I,J)] of pointers to small
		// matrices
		Amatrix_.resize(npatches * npatches * noperator, nullptr);

		SizeType total_size = 0;
		VectorSizeType patch_start(npatches);

		SizeType istart = 0;
		for (SizeType ipatch = 0; ipatch < npatches; ipatch++) {
			total_size += patch_size[ipatch];
			patch_start[ipatch] = istart;
			istart += patch_size[ipatch];
		}

		SizeType nrow_Abatch = total_size;
		SizeType ncol_Abatch = total_size;

		// Allocate memory for Abatch_
		Abatch_.resize(nrow_Abatch * ncol_Abatch * noperator);
		// Allocate memory for ld_Amatrix_
		ld_Amatrix_.resize(npatches * npatches * noperator);

		for (SizeType ioperator = 0; ioperator < noperator;
		     ioperator++) {
			for (SizeType jpatch = 0; jpatch < npatches; jpatch++) {
				for (SizeType ipatch = 0; ipatch < npatches;
				     ipatch++) {

					SizeType ia_start = patch_start[ipatch];
					SizeType ja_start = patch_start[jpatch];
					// set a generic pointer to the small
					// matrices
					ComplexOrRealType *Amat_ = &(Abatch_[f1(
					    ipatch, jpatch, ioperator,
					    nrow_Abatch, ncol_Abatch)]);

					SizeType nrow = patch_size[ipatch];
					SizeType ncol = patch_size[jpatch];

					SizeType ld_Amat = nrow;

					// Vector of sizes of the small matrices
					ld_Amatrix_[f2(ipatch, jpatch,
						       ioperator, npatches)] =
					    patch_size[ipatch];

					// set vector [Tensor (k,I,J)] of
					// pointers to the small matrices
					Amatrix_[f2(ipatch, jpatch, ioperator,
						    npatches)] = Amat_;

					for (SizeType j = 0; j < ncol; j++) {
						for (SizeType i = 0; i < nrow;
						     i++) {
							SizeType ia =
							    ia_start + i;
							SizeType ja =
							    ja_start + j;
							double dval =
							    ia +
							    ja * total_size;
							dval +=
							    static_cast<double>(
								ioperator *
								total_size *
								total_size);
							// fill the small
							// matrices in a weird
							// way. Alberto: need to
							// take care of
							// makeFloat
							Amat_[i + j * ld_Amat] =
							    dval; // makeFloat(dval,-dval);
						}
					}
				}
			}
		}
	}

	// GET METHODS
	// Gonzalo: this will do deep copy, correct?
	std::vector<ComplexOrRealType> get_Xbatch() const {return Abatch_;}

	// This will return a pointer to the first element of the Abatch
        ComplexOrRealType* get_Xbatch_ptr() const {return &Abatch_.front();}
	
        std::vector<ComplexOrRealType *> get_Xmatrix() const {return Amatrix_;}

	VectorSizeType get_ld_Xmatrix() const {return ld_Amatrix_;}


      private:
	SizeType f1(const SizeType &ipatch, const SizeType &jpatch,
		    const SizeType &ioperator, const SizeType &nrow_Abatch,
		    const SizeType &ncol_Abatch) const
	{
		SizeType value = ipatch + jpatch * nrow_Abatch +
				 ioperator * nrow_Abatch * ncol_Abatch;
		return value;
	}

	SizeType f2(const SizeType &ipatch, const SizeType &jpatch,
		    const SizeType &ioperator, const SizeType &npatches) const
	{
		SizeType value = ipatch + jpatch * npatches +
				 ioperator * npatches * npatches;
		return value;
	}

	std::vector<ComplexOrRealType> Abatch_;
	std::vector<ComplexOrRealType *> Amatrix_;
	VectorSizeType ld_Amatrix_;
};

} // namespace DmrgHpc

#endif // DMRGHPC_OPERATORPATCH_HH
