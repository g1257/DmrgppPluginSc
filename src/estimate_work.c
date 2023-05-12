#include "test_vbatch.h"

void get_total_memory( IntegerType noperator, 
                       IntegerType npatches,
                       FpType **Amatrix_, IntegerType *ld_Amatrix_,
                       FpType **Bmatrix_, IntegerType *ld_Bmatrix_,
                       IntegerType left_patch_size_[],
                       IntegerType right_patch_size_[],
                       size_t *ptotal_memory_in_nbytes )
{
        double total_gflops = 0;
        double gmemA = 0;
        double gmemB = 0;
        double gmemBX = 0;
        double gmemXY = 0;

        size_t nbytes = 0;

        nbytes = sizeof(IntegerType)*npatches*npatches;
        IntegerType *nC_ = (IntegerType *) malloc(nbytes);
        assert( nC_ != 0 );

        nbytes = sizeof(IntegerType)*npatches*npatches*noperator;
        IntegerType *gnnz_A_ = (IntegerType *) malloc( nbytes );
        assert( gnnz_A_ != 0 );

        nbytes = sizeof(IntegerType)*npatches*npatches*noperator;
        IntegerType *gnnz_B_ = (IntegerType *) malloc( nbytes );
        assert( gnnz_B_ != 0 );



        setup_nC( noperator,
                  npatches,
                  Amatrix_, ld_Amatrix_,
                  Bmatrix_, ld_Bmatrix_,
                  left_patch_size_,
                  right_patch_size_,

                  nC_,
                  gnnz_A_,
                  gnnz_B_
                );


        estimate_work( npatches,
                       left_patch_size_,
                       right_patch_size_,
                       nC_,
                       &total_gflops,
                       &gmemA,
                       &gmemB,
                       &gmemBX,
                       &gmemXY );

        size_t total_memory_in_bytes = sizeof(FpType) * 
                                        (gmemA + gmemB + gmemBX + gmemXY);

        free( nC_ );
        free( gnnz_A_ );
        free( gnnz_B_ );


        *ptotal_memory_in_nbytes = total_memory_in_bytes;
}

void estimate_work( IntegerType npatches, 
                    IntegerType left_patch_size_[],
                    IntegerType right_patch_size_[],
                    IntegerType nC_[], 
                    double *ptotal_gflops, 
                    double *pgmemA, 
                    double *pgmemB, 
                    double *pgmemBX,
                    double *pgmemXY )
#define nC(ipatch,jpatch) nC_[ ((ipatch)-1) + ((jpatch)-1)*npatches ]
#define left_patch_size(ipatch) left_patch_size_[(ipatch)-1]
#define right_patch_size(ipatch) right_patch_size_[(ipatch)-1]
{
/*
 -------------------
 estimate total work
 -------------------
 */
 const IntegerType ialign = 32;
 const double giga = 1000.0 * 1000.0 * 1000.0;

 assert( ptotal_gflops != NULL );
 assert( pgmemA != NULL );
 assert( pgmemB != NULL );
 assert( pgmemBX != NULL );
  
 double gmemA = 0.0;
 double gmemB = 0.0;
 double gmemBX = 0.0;
 double gmemXY = 0.0; 

 double total_flops = 0.0;
 {
 IntegerType ipatch = 0;
 IntegerType jpatch = 0;

 for(ipatch=1; ipatch <= npatches; ipatch++) {
         gmemXY += left_patch_size(ipatch) * 
                    right_patch_size(ipatch);
         };

 /* 
  * -----------------------
  * count both X, Y vectors 
  * -----------------------
  */
 gmemXY *= 2;  

 for(jpatch=1; jpatch <= npatches; jpatch++) {
 for(ipatch=1; ipatch <= npatches; ipatch++) {
    IntegerType nop = nC(ipatch,jpatch);
    if (nop <= 0) continue;

    double flops_total = 0.0;
    double flops_method1 = 0.0;
    double flops_method2 = 0.0;

    /*
     --------------------------------------
     Note: evaluate (B * X ) * transpose(A)
     --------------------------------------
     */
     
    
    IntegerType nrowA = left_patch_size(ipatch);
    IntegerType ncolA = left_patch_size(jpatch);
    IntegerType nrowB = right_patch_size(ipatch);
    IntegerType ncolB = right_patch_size(jpatch);
    IntegerType ncolX  = ncolA;

    IntegerType ldA = ialign * (( nrowA + (ialign-1))/ialign );
    IntegerType ldB = ialign * (( nrowB + (ialign-1))/ialign );
    IntegerType ldBX = ldB;
    gmemA += nop * ldA * ncolA;
    gmemB += nop * ldB * ncolB;
    gmemBX += nop * ldBX * ncolX;

    cal_kron_flops( nrowA, nrowB, ncolA, ncolB, 
            &flops_total, &flops_method1,   &flops_method2);

    total_flops += flops_method1*nop;
    };
    };
  };
  
 double total_gflops = total_flops/(giga);
 *ptotal_gflops = total_gflops;

 *pgmemA = gmemA;
 *pgmemB = gmemB;
 *pgmemBX = gmemBX;
 *pgmemXY = gmemXY;

}
