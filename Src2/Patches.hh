#ifndef DMRGHPC_PATCHES_HH
#define DMRGHPC_PATCHES_HH

#include "AllocatorCpu.h"
#include "Vector.h"
#include <cmath>

namespace DmrgHpc
{

class Patches
{

	typedef PsimagLite::Vector<SizeType>::Type VectorSizeType;

      public:
	// Alberto: Make copies of this like: left_size_(left_size)
	Patches(SizeType left_size, SizeType right_size)
	    : left_size_(left_size), right_size_(right_size)
	{

		// Gonzalo: these vectors are defined only on stack, Ed had
		// option to define them on heap as well

		target_up_ = (left_size + right_size) / 2;
		target_down_ = target_up_;
		SizeType max_patches = (1 + target_up_) * (1 + target_down_);

		// FIXME: ALIGN max_patches: means finding the closest integer
		// to max_patches which is multiple of 32
		/*
		const SizeType ialign = 32;
		SizeType max_patches_dim =
		ialign*std::ceil((max_patches+ialign)/ialign);
		*/
		const SizeType max_patches_dim = max_patches;

		std::cout << "max_patches_dim=" << max_patches_dim << "\n";

		left_patch_size_.resize(max_patches_dim);
		left_patch_up_.resize(max_patches_dim);
		left_patch_down_.resize(max_patches_dim);

		right_patch_size_.resize(max_patches_dim);
		right_patch_up_.resize(max_patches_dim);
		right_patch_down_.resize(max_patches_dim);
	}

	SizeType generateCombinedPatches(
	    SizeType keep_left_states,
	    SizeType
		keep_right_states) // Gonzalo: I defined this non-const becase
				   // it fills the 6 VectorSizeType vectors
				   // *_patch_* in the constructor. Perhaps we
				   // should just kill this function and putting
				   // it in the constructor.
	{
		assert((bincoeff(10, 3) == 120) &&
		       (bincoeff(10, 7) == bincoeff(10, 3)));

		SizeType nleft_up = 0;
		SizeType nleft_down = 0;
		SizeType nright_up = 0;
		SizeType nright_down = 0;
		SizeType npatch = 0;

		SizeType max_left_up = std::min(left_size_, target_up_);
		SizeType max_left_down = std::min(left_size_, target_down_);
		SizeType max_right_up = std::min(right_size_, target_up_);
		SizeType max_right_down = std::min(right_size_, target_down_);

		const SizeType ld_isvalid_left = (1 + max_left_up);
		const SizeType ld_isvalid_right = (1 + max_right_up);

		VectorSizeType isvalid_left_(ld_isvalid_left *
					     (1 + max_left_down));
		VectorSizeType isvalid_right_(ld_isvalid_right *
					      (1 + max_right_down));

		for (nleft_down = 0; nleft_down <= max_left_down;
		     nleft_down++) {
			for (nleft_up = 0; nleft_up <= max_left_up;
			     nleft_up++) {

				SizeType nright_up = target_up_ - nleft_up;
				SizeType nright_down =
				    target_down_ - nleft_down;

				SizeType isvalid =
				    (0 <= nright_up) &&
				    (nright_up <= max_right_up) &&
				    (0 <= nright_down) &&
				    (nright_down <= max_right_down);
				isvalid_left_[nleft_up +
					      nleft_down * ld_isvalid_left] =
				    isvalid ? 1 : 0;
				isvalid_right_[nright_up +
					       nright_down * ld_isvalid_right] =
				    isvalid ? 1 : 0;
			}
		}

		/*
		--------------------------------
		npatch = sum( isvalid_left(:) );
		--------------------------------
		*/

		{
			SizeType isum = 0;
			for (nleft_down = 0; nleft_down <= max_left_down;
			     nleft_down++) {
				for (nleft_up = 0; nleft_up <= max_left_up;
				     nleft_up++) {
					SizeType isvalid =
					    isvalid_left_[nleft_up +
							  nleft_down *
							      ld_isvalid_left];
					if (isvalid) {
						isum = isum + 1;
					}
				}
			}
			npatch = isum;

			// if (idebug >= 1) {
			printf("gen_patches_comb: isum=%lu\n", isum);
			//}
		}

		const SizeType ld_left_ways = max_left_up + 1;
		const SizeType ld_right_ways = max_right_up + 1;

		std::vector<double> left_ways_(
		    ld_left_ways * (max_left_down + 1), 0.0);
		std::vector<double> right_ways_(
		    ld_right_ways * (max_right_down + 1), 0.0);

		std::vector<double> C_nleft_up_(max_left_up + 1, 0.0);
		std::vector<double> C_nleft_down_(max_left_down + 1, 0.0);

		{
			SizeType nleft_up = 0;
			SizeType nleft_down = 0;

			for (nleft_up = 0; nleft_up <= max_left_up;
			     nleft_up++) {
				C_nleft_up_[nleft_up] =
				    bincoeff(left_size_, nleft_up);
			}

			for (nleft_down = 0; nleft_down <= max_left_down;
			     nleft_down++) {
				C_nleft_down_[nleft_down] =
				    bincoeff(left_size_, nleft_down);
			}
		}
		/*
		%   ------------------------------------------------------
		%   Cmat_left = C_nleft_up(:) * transpose(C_nleft_down(:));
		%   ------------------------------------------------------
		*/

		const SizeType ld_Cmat_left = (1 + max_left_up);
		std::vector<double> Cmat_left_(ld_Cmat_left *
					       (1 + max_left_down));
		{
			SizeType nleft_up = 0;
			SizeType nleft_down = 0;

			for (nleft_down = 0; nleft_down <= max_left_down;
			     nleft_down++) {
				for (nleft_up = 0; nleft_up <= max_left_up;
				     nleft_up++) {
					Cmat_left_[nleft_up +
						   nleft_down * ld_Cmat_left] =
					    C_nleft_up_[nleft_up] *
					    C_nleft_down_[nleft_down];
				}
			}
		}

		{
			SizeType nleft_up = 0;
			SizeType nleft_down = 0;

			for (nleft_down = 0; nleft_down <= max_left_down;
			     nleft_down++) {
				for (nleft_up = 0; nleft_up <= max_left_up;
				     nleft_up++) {

					if (isvalid_left_
						[nleft_up +
						 nleft_down *
						     ld_isvalid_left]) {
						/*
						%
						---------------------------------
						%    note, beware of possible
						overflow %    or loss of
						accuracy %    since
						nchoosek(n,k) can quickly become
						%    very large numbers
						%
						%    for example,
						nchoosek(144,72) = 1.4802*10^42
						%
						---------------------------------
						*/
						left_ways_[nleft_up +
							   nleft_down *
							       ld_left_ways] =
						    C_nleft_up_[nleft_up] *
						    C_nleft_down_[nleft_down];
					}
				}
			}
		}

		std::vector<double> C_nright_up_(max_right_up + 1);
		std::vector<double> C_nright_down_(max_right_down + 1);

		{
			SizeType nright_up = 0;
			SizeType nright_down = 0;

			for (nright_up = 0; nright_up <= max_right_up;
			     nright_up++) {
				C_nright_up_[nright_up] =
				    bincoeff(right_size_, nright_up);
			}

			for (nright_down = 0; nright_down <= max_right_down;
			     nright_down++) {
				C_nright_down_[nright_down] =
				    bincoeff(right_size_, nright_down);
			}
		}
		/*
		%   ----------------------------------------------------------
		%   Cmat_right = C_nright_up(:) * transpose(C_nright_down(:));
		%   ----------------------------------------------------------
		*/
		const SizeType ld_Cmat_right = (1 + max_right_up);
		std::vector<double> Cmat_right_(ld_Cmat_right *
						(1 + max_right_down));

		for (nright_down = 0; nright_down <= max_right_down;
		     nright_down++) {
			for (nright_up = 0; nright_up <= max_right_up;
			     nright_up++) {
				Cmat_right_[nright_up +
					    nright_down * ld_Cmat_right] =
				    C_nright_up_[nright_up] *
				    C_nright_down_[nright_down];
			}
		}

		{
			SizeType nright_up = 0;
			SizeType nright_down = 0;

			for (nright_down = 0; nright_down <= max_right_down;
			     nright_down++) {
				for (nright_up = 0; nright_up <= max_right_up;
				     nright_up++) {

					if (isvalid_right_
						[nright_up +
						 nright_down *
						     ld_isvalid_right]) {
						/*
						%
						---------------------------------
						%    note, beware of possible
						overflow %    or loss of
						accuracy %    since
						nchoosek(n,k) can quickly become
						%    very large numbers
						%
						%    for example,
						nchoosek(144,72) = 1.4802*10^42
						%
						---------------------------------
						*/
						right_ways_[nright_up +
							    nright_down *
								ld_right_ways] =
						    C_nright_up_[nright_up] *
						    C_nright_down_[nright_down];
					}
				}
			}
		}

		double total_left_ways = 0;
		double total_right_ways = 0;
		{

			for (nleft_down = 0; nleft_down <= max_left_down;
			     nleft_down++) {
				for (nleft_up = 0; nleft_up <= max_left_up;
				     nleft_up++) {
					total_left_ways +=
					    left_ways_[nleft_up +
						       nleft_down *
							   ld_left_ways];
				}
			}

			for (nright_down = 0; nright_down <= max_right_down;
			     nright_down++) {
				for (nright_up = 0; nright_up <= max_right_up;
				     nright_up++) {
					total_right_ways +=
					    right_ways_[nright_up +
							nright_down *
							    ld_right_ways];
				}
			}

			// if (idebug >= 1) {
			printf("gen_patches_comb: total_left_ways=%lf, "
			       "total_right_ways=%lf\n",
			       total_left_ways, total_right_ways);
			//}
		}

		/*
		%
		--------------------------------------------------------------------------------------
		%
		% set use_ceil = 1  to generate more patches
		% set use_ceil = 0  to generate fewer patches
		%
		%
		--------------------------------------------------------------------------------------
		% use ceiling() function  would generate at least 1 row per
		valid (nleft_up,nleft_down) % this may generate more patches
		%
		% use round() function  would remove many unlikely or small
		states % this may generate fewer patches
		%
		% using more patches would spread the rows across more patches
		and % may perform less work overall %
		--------------------------------------------------------------------------------------
		*/

		SizeType use_ceil = 0;
		for (nleft_up = 0; nleft_up <= max_left_up; nleft_up++) {
			for (nleft_down = 0; nleft_down <= max_left_down;
			     nleft_down++) {
				double frac =
				    // Gonzalo: we need to define ceil function
				    (left_ways_[nleft_up +
						nleft_down * ld_left_ways] /
				     total_left_ways * keep_left_states);

				left_ways_[nleft_up +
					   nleft_down * ld_left_ways] =
				    (use_ceil) ? std::ceil(frac)
					       : std::round(frac);
			}
		}

		for (nright_up = 0; nright_up <= max_right_up; nright_up++) {
			for (nright_down = 0; nright_down <= max_right_down;
			     nright_down++) {
				double frac =
				    (right_ways_[nright_up +
						 nright_down * ld_right_ways] /
				     total_right_ways * keep_right_states);

				right_ways_[nright_up +
					    nright_down * ld_right_ways] =
				    (use_ceil) ? std::ceil(frac)
					       : std::round(frac);
			}
		}

		npatch = 0;

		for (nleft_down = 0; nleft_down <= max_left_down;
		     nleft_down++) {
			for (nleft_up = 0; nleft_up <= max_left_up;
			     nleft_up++) {
				nright_up = target_up_ - nleft_up;
				nright_down = target_down_ - nleft_down;

				if (isvalid_left_[nleft_up +
						  nleft_down *
						      ld_isvalid_left]) {
					SizeType lsize =
					    left_ways_[nleft_up +
						       nleft_down *
							   ld_left_ways];
					SizeType rsize =
					    right_ways_[nright_up +
							nright_down *
							    ld_right_ways];

					SizeType has_work =
					    (lsize >= 1) && (rsize >= 1);
					if (has_work) {
						npatch = npatch + 1;
						left_patch_size_[npatch - 1] =
						    lsize;
						left_patch_up_[npatch - 1] =
						    nleft_up;
						left_patch_down_[npatch - 1] =
						    nleft_down;

						right_patch_size_[npatch - 1] =
						    rsize;
						right_patch_up_[npatch - 1] =
						    nright_up;
						right_patch_down_[npatch - 1] =
						    nright_down;
					}
				}
			}
		}

		{
			SizeType ipatch = 0;
			for (ipatch = 1; ipatch <= npatch; ipatch++) {
				SizeType isvalid =
				    (left_patch_size_[ipatch - 1] > 0) &&
				    (right_patch_size_[ipatch - 1] > 0);
				assert(isvalid);
			}
		}
		return npatch;
	}

	SizeType hilbertSize(SizeType npatches, SizeType noperator,
			     SizeType keep_left_states,
			     SizeType keep_right_states) const
	{

		SizeType xy_size = 0;

		for (SizeType ipatch = 0; ipatch < npatches; ipatch++) {
			SizeType nrowX = right_patch_size_[ipatch];
			SizeType ncolX = left_patch_size_[ipatch];
			xy_size += (nrowX * ncolX);
		}

		printf("left_size=%lu, right_size=%lu, target_up=%lu, "
		       "target_down=%lu\n",
		       left_size_, right_size_, target_up_, target_down_);
		printf("keep_left_states=%lu, keep_right_states=%lu, "
		       "noperator=%lu, hilbertSize=%lu\n",
		       keep_left_states, keep_right_states, noperator, xy_size);
		printf("npatches=%lu\n", npatches);

		// Gonzalo: we need to define idebug
		// if (idebug >= 1) {
		for (SizeType ipatch = 0; ipatch < npatches; ipatch++) {
			printf("ipatch=%lu, left_patch_size=%lu, "
			       "right_patch_size=%lu\n",
			       ipatch, left_patch_size_[ipatch],
			       right_patch_size_[ipatch]);
		}
		fflush(stdout);
		//}
		return xy_size;
	}

	VectorSizeType right_patch_size() const { std::cout<< right_patch_size_ <<"\n";
		return right_patch_size_; }

	VectorSizeType left_patch_size() const { std::cout<< left_patch_size_ <<"\n"; return left_patch_size_; }

      private:
	double nchoosek(SizeType n, SizeType k) const
	{
		k = std::min(k, n - k);
		if (k == 0) {
			return 1.0;
		}

		double dval = 1.0;
		SizeType i = 0;
		for (i = 1; i <= k; i++) {
			double num = static_cast<double>(n - i + 1);
			double den = static_cast<double>(i);
			dval *= num / den;
		}
		return dval;
	}

	double bincoeff(SizeType n, SizeType k) const { return nchoosek(n, k); }

	SizeType left_size_;
	SizeType right_size_;
	SizeType target_up_;
	SizeType target_down_;
	VectorSizeType left_patch_size_;
	VectorSizeType left_patch_up_;
	VectorSizeType left_patch_down_;
	VectorSizeType right_patch_size_;
	VectorSizeType right_patch_up_;
	VectorSizeType right_patch_down_;
};
} // namespace DmrgHpc
#endif // DMRGHPC_PATCHES_HH
