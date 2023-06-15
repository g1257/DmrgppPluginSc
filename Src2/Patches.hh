#ifndef DMRGHPC_PATCHES_HH
#define DMRGHPC_PATCHES_HH

#include "AllocatorCpu.h"
#include "Vector.h"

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

		SizeType target_up_ = (left_size + right_size) / 2;
		SizeType target_down_ = target_up_;
		SizeType max_patches = (1 + target_up_) * (1 + target_down_);

		// Gonzalo: we should align here
		/*
		const SizeType ialign = 32;
		SizeType max_patches_dim = ialign * Iceil(max_patches, ialign);
		*/
		const SizeType max_patches_dim =
		    max_patches + 1; // ialign * ICEIL( max_patches+1, ialign);

		std::cout << "max_patches_dim=" << max_patches_dim << "\n";

		left_patch_size_.resize(max_patches_dim);
		left_patch_up_.resize(max_patches_dim);
		left_patch_down_.resize(max_patches_dim);

		right_patch_size_.resize(max_patches_dim);
		right_patch_up_.resize(max_patches_dim);
		right_patch_down_.resize(max_patches_dim);
	}

	SizeType generateCombinedPatches(SizeType keep_left_states,
					 SizeType keep_right_states) const
	{
		// Alberto: Take code from Ed's
		return 1;
	}

	SizeType estimateLengthXvector(SizeType npatches, SizeType noperator,
				       SizeType keep_left_states,
				       SizeType keep_right_states)
	{

		SizeType xy_size = 0;
		{
			SizeType ipatch = 0;
			for (ipatch = 1; ipatch <= npatches; ipatch++) {
				SizeType nrowX = right_patch_size_[ipatch - 1];
				SizeType ncolX = left_patch_size_[ipatch - 1];
				xy_size += (nrowX * ncolX);
			};
		}

		printf("left_size=%lu, right_size=%lu, target_up=%lu, "
		       "target_down=%lu\n",
		       left_size_, right_size_, target_up_, target_down_);
		printf("keep_left_states=%lu, keep_right_states=%lu, "
		       "noperator=%lu, xy_size=%lu\n",
		       keep_left_states, keep_right_states, noperator, xy_size);
		printf("npatches=%lu\n", npatches);

		// Gonzalo: we need to define idebug
		// if (idebug >= 1) {
		SizeType ipatch = 0;
		for (ipatch = 1; ipatch <= npatches; ipatch++) {
			printf("ipatch=%lu, left_patch_size=%lu, "
			       "right_patch_size=%lu\n",
			       ipatch, left_patch_size_[ipatch - 1],
			       right_patch_size_[ipatch - 1]);
		};
		fflush(stdout);
		//}

		return xy_size;
	}

	SizeType hilbertSize() const
	{
		// Alberto: Take code from Ed's
		return 1;
	}

      private:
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
