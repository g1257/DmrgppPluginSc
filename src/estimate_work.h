#ifndef ESTIMATE_WORK_H
#define ESTIMATE_WORK_H 1

#ifdef __cplusplus
extern "C" {
#endif

extern
void estimate_work( IntegerType npatches,
                    IntegerType left_patch_size_[],
                    IntegerType right_patch_size_[],
                    IntegerType nC_[],
                    double *ptotal_gflops,
                    double *pgmemA,
                    double *pgmemB,
                    double *pgmemBX,
                    double *pgmemXY
                    );
extern
void get_total_memory( IntegerType noperator, 
                       IntegerType npatches,
                       FpType **Amatrix_, IntegerType *ld_Amatrix_,
                       FpType **Bmatrix_, IntegerType *ld_Bmatrix_,
                       IntegerType left_patch_size_[],
                       IntegerType right_patch_size_[],
                       size_t *ptotal_memory_in_nbytes 
                       );

#ifdef __cplusplus
}
#endif



#endif
