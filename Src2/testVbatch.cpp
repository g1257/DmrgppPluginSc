#include <assert.h>
#include <getopt.h>
#include <string.h>

#include "AllocatorCpu.h"
#include "Patches.hh"
#include "Hamiltonian.hh"

/*
 ---------------------------------------
 simple program to test vbatch
 ---------------------------------------
*/

int main(int argc, char *argv[])
{
    // It's better here to write in cmdline
    // make -DComplexOrRealType=double
    using ComplexOrRealType = double;

    SizeType noperator = 2;
    SizeType left_size = 8;
    SizeType max_keep_states = 2000;

    /*
  -----------------------------------------------------------
  ./test_vbatch -o noperator -n left_sites -m max_keep_states
  -----------------------------------------------------------
  */
    const char *getopt_string = "g:o:n:m:";

    int opt = 0;
    while ((opt = getopt(argc, argv, getopt_string)) != -1) {
        switch(opt) {
        case 'n':
            left_size = std::stoi(optarg);
            break;
        case 'o':
            noperator = std::stoi(optarg);
            break;
        case 'm':
            max_keep_states = std::stoi(optarg);
            break;
        default: /* '?' */
            std::cout<<"Usage: "<<argv[0]<<" [-g max_gpus] [-o noperator] [-n left_size] "<<
                "[-m max_states]\n";
            return EXIT_FAILURE ;
        }
    }

    SizeType right_size = left_size;
    SizeType target_up = (left_size+right_size)/2;
    SizeType target_down = target_up;

    DmrgHpc::Patches patches(left_size,
                             right_size,
                             target_up,
                             target_down);
    SizeType keep_left_states = 4*max_keep_states;
    SizeType keep_right_states = max_keep_states;
    SizeType npatches = patches.generateCombinedPatches(keep_left_states,
                                                        keep_right_states);
    std::cout<<"npatches = "<<npatches<<"\n";

    SizeType hilbertSize = patches.hilbertSize();
    // FIXME: ALIGN hilbert size:
    SizeType hilbertSizeAligned = hilbertSize;
    std::vector<ComplexOrRealType> Xaligned(hilbertSizeAligned);
    std::vector<ComplexOrRealType> Yaligned(hilbertSizeAligned);

    DmrgHpc::Hamiltonian<ComplexOrRealType> hamiltonian(patches, noperator);
    const SizeType ntimes = 3;

    //    double total_time = -dmrg_get_wtime();
    for(SizeType itimes = 0; itimes < ntimes; ++itimes) {
        //      double ttime = -dmrg_get_wtime();
        hamiltonian.apply(Xaligned, Yaligned);
        // unalign Xaligned --> X
        // check on X somehow
    }
}
