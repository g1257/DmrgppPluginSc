include locations.inc
include make.inc

all: libdmrgppPluginSc.a

OBJS=\
	apply_Htarget_vbatch.o \
	cal_kron_flops.o \
	dmrg_malloc.o \
	dmrg_vbatch.o \
	gen_patches_comb.o \
	setup_matrix.o \
	setup_vbatch.o \
	unsetup_vbatch.o \
	setup_nC.o \
	setup_sparse_batch.o \
        unsetup_sparse_batch.o \
        apply_Htarget_sparse.o \
        estimate_work.o \
        BatchedGemm.o

libdmrgppPluginSc.a: $(OBJS)
	ar cr libdmrgppPluginSc.a $(OBJS)

test_vbatch: test_vbatch.c libdmrgppPluginSc.a
	$(CC) $(CFLAGS) -o test_vbatch  test_vbatch.c \
		libdmrgppPluginSc.a $(LIBS)

clean:
	touch libdmrgppPluginSc.a $(OBJS)
	rm libdmrgppPluginSc.a $(OBJS)
	touch test_vbatch test_vbatch.o
	rm test_vbatch test_vbatch.o

apply_Htarget_vbatch.o: apply_Htarget_vbatch.c 
	$(CC) -o apply_Htarget_vbatch.o -c apply_Htarget_vbatch.c -I $(INCLUDES) $(CPPFLAGS)

cal_kron_flops.o: cal_kron_flops.cpp 
	$(CC) -o cal_kron_flops.o -c cal_kron_flops.cpp -I $(INCLUDES) $(CPPFLAGS)

dmrg_malloc.o: dmrg_malloc.cpp 
	$(CC) -o dmrg_malloc.o -c dmrg_malloc.cpp -I $(INCLUDES) $(CPPFLAGS)

dmrg_vbatch.o: dmrg_vbatch.cpp 
	$(CC) -o dmrg_vbatch.o -c dmrg_vbatch.cpp -I $(INCLUDES) $(CPPFLAGS)

gen_patches_comb.o: gen_patches_comb.cpp 
	$(CC) -o gen_patches_comb.o -c gen_patches_comb.cpp -I $(INCLUDES) $(CPPFLAGS)

setup_matrix.o: setup_matrix.cpp 
	$(CC) -o setup_matrix.o -c setup_matrix.cpp -I $(INCLUDES) $(CPPFLAGS)

setup_vbatch.o: setup_vbatch.cpp 
	$(CC) -o setup_vbatch.o -c setup_vbatch.cpp -I $(INCLUDES) $(CPPFLAGS)

unsetup_vbatch.o: unsetup_vbatch.c 
	$(CC) -o unsetup_vbatch.o -c unsetup_vbatch.c -I $(INCLUDES) $(CPPFLAGS)

setup_nC.o: setup_nC.cpp 
	$(CC) -o setup_nC.o -c setup_nC.cpp -I $(INCLUDES) $(CPPFLAGS)

setup_sparse_batch.o: setup_sparse_batch.cpp 
	$(CC) -o setup_sparse_batch.o -c setup_sparse_batch.cpp -I $(INCLUDES) $(CPPFLAGS)

unsetup_sparse_batch.o: unsetup_sparse_batch.cpp 
	$(CC) -o unsetup_sparse_batch.o -c unsetup_sparse_batch.cpp -I $(INCLUDES) $(CPPFLAGS)

apply_Htarget_sparse.o: apply_Htarget_sparse.c 
	$(CC) -o apply_Htarget_sparse.o -c apply_Htarget_sparse.c -I $(INCLUDES) $(CPPFLAGS)

estimate_work.o: estimate_work.cpp 
	$(CC) -o estimate_work.o -c estimate_work.cpp -I $(INCLUDES) $(CPPFLAGS)

BatchedGemm.o: BatchedGemm.cpp 
	$(CC) -o BatchedGemm.o -c BatchedGemm.cpp -I $(INCLUDES) $(CPPFLAGS)

