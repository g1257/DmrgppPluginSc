CXX = g++ -frecord-gcc-switches 
CPPFLAGS = -pedantic -std=c++11 -Wall -Wendif-labels -I/usr/include/hdf5/serial -DUSE_BOOST -g3 -Werror -lgomp -I ../../PsimagLite -I ../../PsimagLite/src -I Engine
LDFLAGS =  -L../../PsimagLite/lib -L../../../PsimagLite/lib -lpsimaglite -L/usr/lib/x86_64-linux-gnu/hdf5/serial/ -lhdf5_hl_cpp -lhdf5_cpp -lhdf5_hl -lhdf5 -lblas -llapack

all: testVbatch

testVbatch: testVbatch.o Makefile
	$(CXX) -o testVbatch $(LDFLAGS) testVbatch.o

testVbatch.o: testVbatch.cpp Makefile
	$(CXX) -c $(CPPFLAGS) testVbatch.cpp

