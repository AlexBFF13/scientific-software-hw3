#ifndef blas_lapack_hpp
#define blas_lapack_hpp

#include <algorithm>
#include <cassert>
#include <type_traits>  // std::is_same_v

#include "matrix.hpp"
#include "vector.hpp"

// C interfaces to the BLAS/LAPACK routines (Fortran): lowercase name with a
// trailing underscore, every argument passed by address.
// d...: double precision, s...: single precision (float).
extern "C" {

// BLAS level 3: solve op(A) * X = alpha * B (side = 'L'), A triangular.
// B (m x n) is overwritten with X.
void dtrsm_(const char* side, const char* uplo, const char* transa,
            const char* diag, const int* m, const int* n, const double* alpha,
            const double* A, const int* lda, double* B, const int* ldb);
void strsm_(const char* side, const char* uplo, const char* transa,
            const char* diag, const int* m, const int* n, const float* alpha,
            const float* A, const int* lda, float* B, const int* ldb);

// BLAS level 3: C = alpha * op(A) * op(B) + beta * C, op(A) m x k, op(B) k x n.
void dgemm_(const char* transa, const char* transb, const int* m, const int* n,
            const int* k, const double* alpha, const double* A, const int* lda,
            const double* B, const int* ldb, const double* beta, double* C,
            const int* ldc);
void sgemm_(const char* transa, const char* transb, const int* m, const int* n,
            const int* k, const float* alpha, const float* A, const int* lda,
            const float* B, const int* ldb, const float* beta, float* C,
            const int* ldc);

// LAPACK: LU factorization with partial pivoting of an m x n matrix A.
// ipiv (size min(m,n)) is 1-based: row i was swapped with row ipiv[i].
void dgetrf_(const int* m, const int* n, double* A, const int* lda, int* ipiv,
             int* info);
void sgetrf_(const int* m, const int* n, float* A, const int* lda, int* ipiv,
             int* info);
}

namespace tws {

// The wrappers below work for T = double and T = float: if constexpr picks
// the d... or s... routine at compile time (the other branch is not compiled).

/**
 * Solves L * X = B with L unit lower triangular (BLAS dtrsm/strsm).
 * The solution X is stored in B. Only the strictly lower part of L is read.
 */
template <typename T>
void trsm_ll_blas(const matrixview<T> L, matrixview<T> B)
{
    static_assert(std::is_same_v<T, double> || std::is_same_v<T, float>);
    assert(L.num_rows() == L.num_columns());
    assert(L.num_rows() == B.num_rows());
    const char side = 'L', uplo = 'L', transa = 'N', diag = 'U';
    const int m = B.num_rows();
    const int n = B.num_columns();
    const T alpha = 1.;
    const int lda = L.ldim();
    const int ldb = B.ldim();
    if constexpr (std::is_same_v<T, double>) {
        dtrsm_(&side, &uplo, &transa, &diag, &m, &n, &alpha, L.data(), &lda,
               B.data(), &ldb);
    }
    else {
        strsm_(&side, &uplo, &transa, &diag, &m, &n, &alpha, L.data(), &lda,
               B.data(), &ldb);
    }
}

/**
 * C = alpha * A * B + beta * C (BLAS dgemm/sgemm).
 */
template <typename T>
void matmul_blas(const matrixview<T> A, const matrixview<T> B,
                 matrixview<T> C, const T alpha, const T beta)
{
    static_assert(std::is_same_v<T, double> || std::is_same_v<T, float>);
    assert(A.num_columns() == B.num_rows());
    assert(A.num_rows() == C.num_rows());
    assert(B.num_columns() == C.num_columns());
    const char trans = 'N';
    const int m = C.num_rows();
    const int n = C.num_columns();
    const int k = A.num_columns();
    const int lda = A.ldim();
    const int ldb = B.ldim();
    const int ldc = C.ldim();
    if constexpr (std::is_same_v<T, double>) {
        dgemm_(&trans, &trans, &m, &n, &k, &alpha, A.data(), &lda, B.data(),
               &ldb, &beta, C.data(), &ldc);
    }
    else {
        sgemm_(&trans, &trans, &m, &n, &k, &alpha, A.data(), &lda, B.data(),
               &ldb, &beta, C.data(), &ldc);
    }
}

/**
 * LU factorization with partial pivoting (LAPACK dgetrf/sgetrf).
 * ipiv is returned as LAPACK gives it: 1-based.
 */
template <typename T>
void getrf(matrixview<T> A, vectorview<int> ipiv)
{
    static_assert(std::is_same_v<T, double> || std::is_same_v<T, float>);
    assert(ipiv.size() == std::min(A.num_rows(), A.num_columns()));
    assert(ipiv.stride() == 1);  // LAPACK needs a contiguous array
    const int m = A.num_rows();
    const int n = A.num_columns();
    const int lda = A.ldim();
    int info;
    if constexpr (std::is_same_v<T, double>) {
        dgetrf_(&m, &n, A.data(), &lda, ipiv.data(), &info);
    }
    else {
        sgetrf_(&m, &n, A.data(), &lda, ipiv.data(), &info);
    }
    // The asserts above and below catch programming errors (wrong sizes, a
    // strided ipiv, an illegal argument), not bad input data. They are active
    // in the test build (no -DNDEBUG) and removed in the timing build.
    assert(info >= 0);  // info < 0: argument -info was illegal
                        // info > 0: U(info-1, info-1) is exactly zero
}

}  // namespace tws

#endif
