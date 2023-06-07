
#ifndef ANALYSIS_H

#define ANALYSIS_H 1

#include <math.h>

#ifndef MOD
#define MOD(x,y) ((x)%(y))
#endif

int indx2f2(const int& i,const int& j,const int& lda);

/*
#ifndef indx2f
#define indx2f(i,j,lda)  (((i)-1) + ((j)-1)*(lda))
#endif
*/
#ifdef __cplusplus
extern "C" {
#endif

extern 
int gen_patches_comb( 
          int left_size,
          int right_size,
          int target_up, 
          int target_down, 
          int keep_left_states,
          int keep_right_states,

          int left_patch_size_[],
          int right_patch_size_[],

          int left_patch_up_[],
          int left_patch_down_[],
          int right_patch_up_[],
          int right_patch_down_[]
          );

     
       
extern
void cal_kron_flops( 
           int nrowA, int nrowB, 
           int ncolA, int ncolB,
           double *pflops_total,
           double *pflops_method1,
           double *pflops_method2 );

#ifdef __cplusplus
}
#endif
 



   
#endif
