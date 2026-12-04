ifndef MATRIXLIBRARY
$(error MATRIXLIBRARY is not set, set it using export MATRIXLIBRARY=<path_to_tws_matrix>)
endif

CXX=g++

CXXFLAGS=-std=c++20 -Wall -Wextra -pedantic -O3 -march=native -DNDEBUG

# LAPACK uses BLAS, so -llapack comes first
LIBS=-llapack -lblas

HEADERS=lu.hpp triangular_solve.hpp matmul.hpp blas_lapack.hpp

all: run_all_code time_lu test_lu

run_all_code: run_all_code.cpp $(HEADERS)
	$(CXX) $(CXXFLAGS) -o $@ $< -I$(MATRIXLIBRARY) $(LIBS)

time_lu: time_lu.cpp $(HEADERS)
	$(CXX) $(CXXFLAGS) -o $@ $< -I$(MATRIXLIBRARY) $(LIBS)

test_lu: test_lu.cpp $(HEADERS)
	$(CXX) $(CXXFLAGS) -o $@ $< -I$(MATRIXLIBRARY) $(LIBS)

clean:
	rm -f run_all_code time_lu test_lu *.o
