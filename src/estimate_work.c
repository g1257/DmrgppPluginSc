#include "test_vbatch.h"

void get_total_memory( int npatches, 
                       int left_patch_size_[],
                       int right_patch_size_[],
                       int nC_[],
                       size_t *ptotal_memory_in_nbytes )
{
        double total_gflops = 0;
        double gmemA = 0;
        double gmemB = 0;
        double gmemBX = 0;
        double gmemXY = 0;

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

        *ptotal_memory_in_nbytes = total_memory_in_bytes;
}

void estimate_work( int npatches, 
                    int left_patch_size_[],
                    int right_patch_size_[],
                    int nC_[], 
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
 const int ialign = 32;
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
 int ipatch = 0;
 int jpatch = 0;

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
    int nop = nC(ipatch,jpatch);
    if (nop <= 0) continue;

    double flops_total = 0.0;
    double flops_method1 = 0.0;
    double flops_method2 = 0.0;

    /*
     --------------------------------------
     Note: evaluate (B * X ) * transpose(A)
     --------------------------------------
     */
     
    
    int nrowA = left_patch_size(ipatch);
    int ncolA = left_patch_size(jpatch);
    int nrowB = right_patch_size(ipatch);
    int ncolB = right_patch_size(jpatch);
    int ncolX  = ncolA;

    int ldA = ialign * (( nrowA + (ialign-1))/ialign );
    int ldB = ialign * (( nrowB + (ialign-1))/ialign );
    int ldBX = ldB;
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
