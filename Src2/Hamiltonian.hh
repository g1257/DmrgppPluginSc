#ifndef HAMILTONIAN_HH
#define HAMILTONIAN_HH

#include <vector>
#include "AllocatorCpu.h"

namespace DmrgHpc {

template<typename ComplexOrRealType>
class Hamiltonian {

public:

    // Alberto: Make shallow copy of patches object and of noperator
    Hamiltonian(const Patches& patches, SizeType noperator)
    {}

    void apply(std::vector<ComplexOrRealType>& X,
               const std::vector<ComplexOrRealType>& Y) const
    {
        // FIXME: implement
    }
};
}

#endif // HAMILTONIAN_HH
