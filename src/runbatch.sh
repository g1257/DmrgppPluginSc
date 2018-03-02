cd $HOME/DMRG/dmrgppPluginSc/src

export MAGMA_DIR=$HOME/MAGMA/magma-2.2.0
export CUDA_DIR=/usr/local/cuda
export LD_LIBRARY_PATH=$LD_LIBRARY_PATH:$MAGMA_DIR/lib:$CUDA_DIR/lib64:/usr/lib

export OMP_STACKSIZE=2G
export OMP_NUM_THREADS=8
export OPENBLAS_NUM_THREADS=1

cp make.inc.magma make.inc
make clean; make -j; make test_vbatch; mv test_vbatch test_vbatch_magma;

cp make.inc.openmp make.inc
make clean; make -j; make test_vbatch; mv test_vbatch test_vbatch_omp;


./test_vbatch_magma -o 4 -n 16 -m 1024 > magma_4_16_1k.txt
./test_vbatch_magma -o 4 -n 16 -m 2048 > magma_4_16_2k.txt
./test_vbatch_magma -o 4 -n 16 -m 4096 > magma_4_16_4k.txt


./test_vbatch_omp -o 4 -n 16 -m 1024 > omp_4_16_1k.txt
./test_vbatch_omp -o 4 -n 16 -m 2048 > omp_4_16_2k.txt
./test_vbatch_omp -o 4 -n 16 -m 4096 > omp_4_16_4k.txt


