#ifndef ESTIMATE_WORK_H
#define ESTIMATE_WORK_H 1

extern
void estimate_work( int npatches,
                    int left_patch_size_[],
                    int right_patch_size_[],
                    int nC_[],
                    double *ptotal_gflops,
                    double *pgmemA,
                    double *pgmemB,
                    double *pgmemBX
                    );
#endif
