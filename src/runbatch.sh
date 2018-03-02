cd $HOME/DMRG/dmrgppPluginSc/src

export MAGMA_DIR=$HOME/MAGMA/magma-2.2.0
export CUDA_DIR=/usr/local/cuda
export LD_LIBRARY_PATH=$LD_LIBRARY_PATH:$MAGMA_DIR/lib:$CUDA_DIR/lib64:/usr/lib

export OMP_STACKSIZE=2G
export OPENBLAS_NUM_THREADS=1

cp make.inc.magma make.inc
make clean; make -j; make test_vbatch; mv test_vbatch test_vbatch_magma;

cp make.inc.openmp make.inc
make clean; make -j; make test_vbatch; mv test_vbatch test_vbatch_omp;


nop=2
nsite=16
export OMP_NUM_THREADS=1
./test_vbatch_magma -o $nop -n $nsite -m 1024 > magma_${nop}_${nsite}_1024.txt
./test_vbatch_magma -o $nop -n $nsite -m 2048 > magma_${nop}_${nsite}_2048.txt
./test_vbatch_magma -o $nop -n $nsite -m 4096 > magma_${nop}_${nsite}_4096.txt
./test_vbatch_magma -o $nop -n $nsite -m 8192 > magma_${nop}_${nsite}_8192.txt

export OMP_NUM_THREADS=4
./test_vbatch_omp -o $nop -n $nsite -m 1024 > omp_${nop}_${nsite}_1024_${OMP_NUM_THREADS}.txt
./test_vbatch_omp -o $nop -n $nsite -m 2048 > omp_${nop}_${nsite}_2048_${OMP_NUM_THREADS}.txt
./test_vbatch_omp -o $nop -n $nsite -m 4096 > omp_${nop}_${nsite}_4096_${OMP_NUM_THREADS}.txt
./test_vbatch_omp -o $nop -n $nsite -m 8192 > omp_${nop}_${nsite}_8192.txt

export OMP_NUM_THREADS=8
./test_vbatch_omp -o $nop -n $nsite -m 1024 > omp_${nop}_${nsite}_1024_${OMP_NUM_THREADS}.txt
./test_vbatch_omp -o $nop -n $nsite -m 2048 > omp_${nop}_${nsite}_2048_${OMP_NUM_THREADS}.txt
./test_vbatch_omp -o $nop -n $nsite -m 4096 > omp_${nop}_${nsite}_4096_${OMP_NUM_THREADS}.txt
./test_vbatch_omp -o $nop -n $nsite -m 8192 > omp_${nop}_${nsite}_8192.txt


export OMP_NUM_THREADS=16
./test_vbatch_omp -o $nop -n $nsite -m 1024 > omp_${nop}_${nsite}_1024_${OMP_NUM_THREADS}.txt
./test_vbatch_omp -o $nop -n $nsite -m 2048 > omp_${nop}_${nsite}_2048_${OMP_NUM_THREADS}.txt
./test_vbatch_omp -o $nop -n $nsite -m 4096 > omp_${nop}_${nsite}_4096_${OMP_NUM_THREADS}.txt
./test_vbatch_omp -o $nop -n $nsite -m 8192 > omp_${nop}_${nsite}_8192.txt
