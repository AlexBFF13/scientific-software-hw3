#ifndef lu_hpp
#define lu_hpp

#include <cassert>

#include "matrix.hpp"
#include "vector.hpp"
#include "matmul.hpp"
#include "triangular_solve.hpp"
#include "blas_lapack.hpp"

namespace tws {


/** 
 * Calculates the LU decomposition with partial pivoting of a nonsingular matrix A.
 *
 * The LU decomposition is stored in A, where the lower triangular part
 * of A contains the lower triangular matrix L and the upper triangular part of
 * A contains the upper triangular matrix U.
 * 
 * This is the initial version of the LU decomposition provided by the assistants.
 * NOTE: do not change this function.
 *
 * @param A [in,out] size m x n matrix
 *                   On input, the matrix A.
 *                   On output,
 *                   The strictly lower triangular part of A contains
 *                   the lower triangular matrix L. The diagonal of L is 1,
 *                   so we don't store it. The upper triangular part of A
 *                   contains the upper triangular matrix U.
 *                   Note:
 *                   If m > n, L is lower trapezoidal instead.
 *                   If m < n, U is upper trapezoidal instead.
 * 
 * @param ipiv [out] size min(m,n) vector of integers
 *                   On output, the vector ipiv contains the permutation of the
 *                   rows of A. The permutation is encoded as follows:
 *                   ipiv[i] = j means that the i-th row of A has been swapped
 *                   with the j-th row of A.
 *                   Example code to apply P to a matrix B :
 *                   for(int i = 0; i < std::min(m,n); ++i){ 
 *                       for(int j = 0; j < n; ++j){
 *                          std::swap(B(i,j), B(ipiv[i],j));
 *                       }
 *                   }
 *                   Example code to apply P**T to a matrix B :
 *                   for(int i = std::min(m,n)-1; i >= 0; --i){
 *                      for(int j = 0; j < n; ++j){
 *                         std::swap(B(i,j), B(ipiv[i],j));
 *                      }
 *                   }
 */
template <typename T>
void lu_v1(matrixview<T> A, vectorview<int> ipiv)
{
    assert(ipiv.size() == std::min(A.num_rows(), A.num_columns()));

    int m = A.num_rows();
    int n = A.num_columns();
    for (int j = 0; j < std::min(m, n); ++j) {
        // Find the pivot element.
        // We take the largest element in the column.
        int pivot = j;
        for (int i = j + 1; i < m; ++i) {
            if (std::abs(A(i, j)) > std::abs(A(pivot, j))) {
                pivot = i;
            }
        }
        ipiv[j] = pivot;

        // Apply the row swap to A.
        if (j != pivot) {
            for (int k = 0; k < n; ++k) {
                std::swap(A(j, k), A(pivot, k));
            }
        }

        for (int i = j + 1; i < m; ++i) {
            A(i, j) = A(i, j) / A(j, j);
            for (int k = j + 1; k < n; ++k) {
                A(i, k) = A(i, k) - A(i, j) * A(j, k);
            }
        }
    }
}

/**
 * See the documentation of the lu function.
 *
 * Slightly optimized version of the LU decomposition.
 */
template <typename T>
void lu_v2(matrixview<T> A, vectorview<int> ipiv)
{
    assert(ipiv.size() == std::min(A.num_rows(), A.num_columns()));

    int m = A.num_rows();
    int n = A.num_columns();
    int k_max = std::min(m, n);
    for (int j = 0; j < k_max; ++j) {
        // Find the pivot element (walks down column j: already contiguous).
        int pivot = j;
        for (int i = j + 1; i < m; ++i) {
            if (std::abs(A(i, j)) > std::abs(A(pivot, j))) {
                pivot = i;
            }
        }
        ipiv[j] = pivot;

        // Apply the row swap to A (as in lu_v1).
        if (j != pivot) {
            for (int k = 0; k < n; ++k) {
                std::swap(A(j, k), A(pivot, k));
            }
        }

        // Compute all multipliers of column j first: the update below needs
        // the whole column.
        for (int i = j + 1; i < m; ++i) {
            A(i, j) = A(i, j) / A(j, j);
        }

        // Update the trailing block column by column (k outer, i inner):
        // the inner loop walks down columns k and j, contiguous in column-major.
        for (int k = j + 1; k < n; ++k) {
            const T a_jk = A(j, k);   // fixed during the inner loop
            for (int i = j + 1; i < m; ++i) {
                A(i, k) = A(i, k) - A(i, j) * a_jk;
            }
        }
    }
}

/**
 * Applies the row swaps stored in ipiv to B, in order:
 * row i of B is swapped with row ipiv[i], for i = 0, ..., ipiv.size()-1.
 * Column by column, so the memory accesses stay inside one column.
 */
template <typename T>
void apply_row_swaps(matrixview<T> B, const vectorview<int> ipiv)
{
    for (int k = 0; k < B.num_columns(); ++k) {
        for (int i = 0; i < ipiv.size(); ++i) {
            if (ipiv[i] != i) {
                std::swap(B(i, k), B(ipiv[i], k));
            }
        }
    }
}

/**
 * Recursive LU factorization with partial pivoting (shared by lu_v3 and lu_v4).
 * use_blas = false: own trsm_ll_v2 and matmul_blocks (lu_v3)
 * use_blas = true:  BLAS dtrsm and dgemm (lu_v4)
 * use_blas is a template parameter: the choice is made at compile time and
 * the branch that is not used is not compiled (if constexpr).
 * ipiv, A: as in lu_v1.
 *
 * Split the columns in two: A = [A0 | A1], A0 has n1 columns.
 *   1. P0 [A00; A10] = [L00; L10] U00   (recursive LU of the left panel)
 *   2. [A01; A11] <- P0 [A01; A11]      (apply the swaps to the right part)
 *   3. L00 U01 = A01                    (triangular solve)
 *   4. A11 <- A11 - L10 U01             (matrix-matrix multiplication)
 *   5. P1 A11 = L11 U11                 (recursive LU of the updated A11)
 *   6. L10 <- P1 L10                    (apply the swaps to the left part)
 */
template <bool use_blas, typename T>
void lu_recursive(matrixview<T> A, vectorview<int> ipiv)
{
    int m = A.num_rows();
    int n = A.num_columns();
    int k = std::min(m, n);

    // Base case: small in one of the dimensions.
    if (k <= recursion_cutoff) {
        lu_v2(A, ipiv);
        return;
    }

    int n1 = k / 2;
    matrixview<T> A0 = A.submatrix(0, m, 0, n1);    // left panel [A00; A10]
    matrixview<T> A1 = A.submatrix(0, m, n1, n);    // right part [A01; A11]
    matrixview<T> L00 = A.submatrix(0, n1, 0, n1);
    matrixview<T> L10 = A.submatrix(n1, m, 0, n1);
    matrixview<T> A01 = A.submatrix(0, n1, n1, n);
    matrixview<T> A11 = A.submatrix(n1, m, n1, n);
    vectorview<int> ipiv0 = ipiv.subvector(0, n1);
    vectorview<int> ipiv1 = ipiv.subvector(n1, k);

    // 1. LU of the left panel (all m rows, so the pivot is searched in the
    //    whole column).
    lu_recursive<use_blas>(A0, ipiv0);

    // 2. Apply its row swaps to the right part.
    apply_row_swaps(A1, ipiv0);

    // 3. U01 = L00^{-1} A01 (stored in A01).
    // 4. A11 <- A11 - L10 * U01.
    if constexpr (use_blas) {
        trsm_ll_blas(L00, A01);
        matmul_blas(L10, A01, A11, T(-1), T(1));
    }
    else {
        trsm_ll_v2(L00, A01);
        matmul_blocks(L10, A01, A11, T(-1), T(1));
    }

    // 5. LU of the updated A11. Its pivots are relative to row n1.
    lu_recursive<use_blas>(A11, ipiv1);

    // 6. Apply those row swaps to L10 (same rows, still relative to row n1),
    //    then make the pivots relative to row 0 of A.
    apply_row_swaps(L10, ipiv1);
    for (int i = 0; i < ipiv1.size(); ++i) {
        ipiv1[i] += n1;
    }
}

/**
 * See the documentation of the lu function.
 *
 * Recursive version of the LU decomposition.
 */
template <typename T>
void lu_v3(matrixview<T> A, vectorview<int> ipiv)
{
    assert(ipiv.size() == std::min(A.num_rows(), A.num_columns()));
    lu_recursive<false>(A, ipiv);
}

/**
 * See the documentation of the lu function.
 *
 * Recursive version of the LU decomposition.
 * Uses efficient BLAS implementations where possible.
 */
template <typename T>
void lu_v4(matrixview<T> A, vectorview<int> ipiv)
{
    assert(ipiv.size() == std::min(A.num_rows(), A.num_columns()));
    lu_recursive<true>(A, ipiv);
}

/**
 * See the documentation of the lu function.
 *
 * Wrapper around the LU factorization from LAPACK.
 */
template <typename T>
void lu_lapack(matrixview<T> A, vectorview<int> ipiv)
{
    if (A.num_rows() == 0 || A.num_columns() == 0) {
        return;  // nothing to factor (LAPACK rejects lda = 0)
    }
    getrf(A, ipiv);
    // LAPACK (Fortran) counts rows from 1, we count from 0.
    for (int i = 0; i < ipiv.size(); ++i) {
        ipiv[i] -= 1;
    }
}

// All LU methods with their names, shared by test_lu.cpp and time_lu.cpp,
// so the list is written once.
template <typename T>
using lu_fn = void (*)(matrixview<T>, vectorview<int>);

const int n_lu_methods = 5;
inline constexpr const char* lu_names[n_lu_methods] = {
    "lu_v1", "lu_v2", "lu_v3", "lu_v4", "lu_lapack"};
template <typename T>
inline constexpr lu_fn<T> lu_methods[n_lu_methods] = {
    lu_v1<T>, lu_v2<T>, lu_v3<T>, lu_v4<T>, lu_lapack<T>};

}  // namespace tws

#endif