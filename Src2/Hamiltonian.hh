#ifndef DMRGHPC_HAMILTONIAN_HH
#define DMRGHPC_HAMILTONIAN_HH

#include "AllocatorCpu.h"
#include "ConnectionsBatched.hh"
#include "OperatorPatch.hh"
#include <vector>

namespace DmrgHpc
{

template <typename ComplexOrRealType> class Hamiltonian
{
	typedef ConnectionsBatched<ComplexOrRealType> ConnectionsBatchedType;

      public:
	// Alberto: Make shallow copy of patches object and of noperator
	Hamiltonian(const Patches &patches, SizeType noperator,
		    const ConnectionsBatchedType &connections_batched)
	    : patches_(patches), noperator_(noperator),
	      connections_batched_(connections_batched)
	{
	}

	void apply(std::vector<ComplexOrRealType> &X,
		   const std::vector<ComplexOrRealType> &Y) const
	{
		// FIXME: implement Take Ed's code
	}

      private:
	const Patches &patches_;
	SizeType noperator_;
	// OperatorPatch a_patch_;
	const ConnectionsBatchedType &connections_batched_;
};
} // namespace DmrgHpc

#endif // DMRGHPC_HAMILTONIAN_HH
