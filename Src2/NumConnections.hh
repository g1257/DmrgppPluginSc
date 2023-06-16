#ifndef DMRGHPC_NUM_CONNECTIONS_HH
#define DMRGHPC_NUM_CONNECTIONS_HH

#include "AllocatorCpu.h"
#include "Vector.h"

namespace DmrgHpc
{

template <typename ComplexOrRealType> class NumConnections
{
	typedef PsimagLite::Vector<SizeType>::Type VectorSizeType;

      public:
	NumConnections(SizeType noperator, SizeType npatches,
		       const std::vector<ComplexOrRealType *> &Amatrix,
		       const VectorSizeType &ld_Amatrix,
		       const std::vector<ComplexOrRealType *> &Bmatrix,
		       const VectorSizeType &ld_Bmatrix,
		       const VectorSizeType &left_patch_size,
		       const VectorSizeType &right_patch_size)
	{
		/* This implements (setup_nC)
		 * */
		const int idebug = 1;

		nC_.resize(noperator * npatches * npatches);
		gnnz_A_.resize(noperator * npatches * npatches);
		gnnz_B_.resize(noperator * npatches * npatches);

		for (SizeType ioperator = 0; ioperator < noperator;
		     ioperator++) {
			for (SizeType jpatch = 0; jpatch < npatches; jpatch++) {
				for (SizeType ipatch = 0; ipatch < npatches;
				     ipatch++) {

					ComplexOrRealType *Amat_ =
					    Amatrix[index3(ipatch, jpatch,
							   ioperator,
							   npatches)];
					ComplexOrRealType *Bmat_ =
					    Bmatrix[index3(ipatch, jpatch,
							   ioperator,
							   npatches)];
					SizeType ld_Amat = ld_Amatrix[index3(
					    ipatch, jpatch, ioperator,
					    npatches)];
					SizeType ld_Bmat = ld_Bmatrix[index3(
					    ipatch, jpatch, ioperator,
					    npatches)];

					SizeType nrowA =
					    left_patch_size[ipatch];
					SizeType ncolA =
					    left_patch_size[jpatch];

					SizeType nrowB =
					    right_patch_size[ipatch];
					SizeType ncolB =
					    right_patch_size[jpatch];

					SizeType nnz_Amat = 0;
					SizeType nnz_Bmat = 0;

					/*
		   --------------------------------------------------------------
		   Note: treat a NULL pointer as pointer to a matrix of all
		   zeros
		   --------------------------------------------------------------
		   */
					if (Amat_ == NULL) {
						nnz_Amat = 0;
					} else {
						for (SizeType ja = 0;
						     ja < ncolA; ja++) {
							for (SizeType ia = 0;
							     ia < nrowA; ia++) {

								nnz_Amat +=
								    ((Amat_
									  [ia +
									   ja *
									       ld_Amat] ==
								      ComplexOrRealType(
									  0))
									 ? 0
									 : 1);
							}
						}
					}

					if (Bmat_ == NULL) {
						nnz_Bmat = 0;
					} else {
						for (SizeType jb = 0;
						     jb < ncolB; jb++) {
							for (SizeType ib = 0;
							     ib < nrowB; ib++) {
								nnz_Bmat +=
								    ((Bmat_
									  [ib +
									   jb *
									       ld_Bmat] ==
								      ComplexOrRealType(
									  0))
									 ? 0
									 : 1);
							}
						}
					}
					gnnz_A_[index3(ipatch, jpatch,
						       ioperator, npatches)] =
					    nnz_Amat;
					gnnz_B_[index3(ipatch, jpatch,
						       ioperator, npatches)] =
					    nnz_Bmat;

					SizeType is_zero_Amat = (nnz_Amat == 0);
					SizeType is_zero_Bmat = (nnz_Bmat == 0);
					if (is_zero_Amat || is_zero_Bmat) {
						/*
			  ---------------------------------------------------------
			  ignore this operator since kron(Amat,Bmat) is zero
			  matrix
			  ---------------------------------------------------------
			  */
					} else {
						/*
			  ------------------------------------------
			  pair of non-zero Amat(k), Bmat(k) matrices
			  ------------------------------------------
			  */
						nC_[ipatch +
						    jpatch * npatches] =
						    nC_[ipatch +
							jpatch * npatches] +
						    1;
					}
				} /* end for jpatch */
			}         /* end for ipatch */
		}                 /* end for ioperator */

		if (idebug >= 1) {
			/*
			 * ----------------------------------
			 * count total number of IntegerTypeeractions
			 * ----------------------------------
			 */
			SizeType total_number = 0;
			for (SizeType jpatch = 0; jpatch < npatches; jpatch++) {
				for (SizeType ipatch = 0; ipatch < npatches;
				     ipatch++) {
					total_number +=
					    nC_[ipatch + jpatch * npatches];
				}
			}
			printf("setup_nC:npatches=%lu,noperator=%lu,total_"
			       "number=%lu\n",
			       npatches, noperator, total_number);
		}
	}

	// GET METHODS
	VectorSizeType get_nC() const { return nC_; }
	VectorSizeType get_gnnz_A() const { return gnnz_A_; }
	VectorSizeType get_gnnz_B() const { return gnnz_B_; }

      private:
	SizeType index3(const SizeType &ipatch, const SizeType &jpatch,
			const SizeType &ioperator, const SizeType &npatches)
	{
		SizeType value = ipatch + jpatch * npatches +
				 ioperator * npatches * npatches;
		return value;
	}

	VectorSizeType nC_;
	VectorSizeType gnnz_A_;
	VectorSizeType gnnz_B_;
};

} // namespace DmrgHpc

#endif // DMRGHPC_NUM_CONNECTIONS_HH
