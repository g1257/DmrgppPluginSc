#ifndef ESTIMATE_WORK_H
#define ESTIMATE_WORK_H 1

#ifdef __cplusplus
extern "C" {
#endif

extern
void estimate_work( int npatches,
                    int left_patch_size_[],
                    int right_patch_size_[],
                    int nC_[],
                    double *ptotal_gflops,
                    double *pgmemA,
                    double *pgmemB,
                    double *pgmemBX,
                    double *pgmemXY
                    );
extern
void get_total_memory( int noperator, 
                       int npatches,
                       FpType **Amatrix_, int *ld_Amatrix_,
                       FpType **Bmatrix_, int *ld_Bmatrix_,
                       int left_patch_size_[],
                       int right_patch_size_[],
                       size_t *ptotal_memory_in_nbytes 
                       );

#ifdef __cplusplus
}
#endif



#endif
