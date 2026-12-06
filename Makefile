ifndef MATRIXLIBRARY
$(error MATRIXLIBRARY is not set, set it using export MATRIXLIBRARY=<path_to_tws_matrix>)
endif

CXX=g++

# flags for every program
CXXFLAGS=-std=c++20 -Wall -Wextra -pedantic

# timing build: optimized, asserts removed
OPTFLAGS=-O3 -march=native -DNDEBUG

# test build: optimized, asserts kept on (no -DNDEBUG)
TESTFLAGS=-O2 -march=native

# LAPACK uses BLAS, so -llapack comes first
LIBS=-llapack -lblas

HEADERS=lu.hpp triangular_solve.hpp matmul.hpp blas_lapack.hpp

.PHONY: all clean

all: run_all_code time_lu test_lu

run_all_code: run_all_code.cpp $(HEADERS)
	$(CXX) $(CXXFLAGS) $(TESTFLAGS) -o $@ $< -I$(MATRIXLIBRARY) $(LIBS)

time_lu: time_lu.cpp $(HEADERS)
	$(CXX) $(CXXFLAGS) $(OPTFLAGS) -o $@ $< -I$(MATRIXLIBRARY) $(LIBS)

test_lu: test_lu.cpp $(HEADERS)
	$(CXX) $(CXXFLAGS) $(TESTFLAGS) -o $@ $< -I$(MATRIXLIBRARY) $(LIBS)

clean:
	rm -f run_all_code time_lu test_lu *.o
