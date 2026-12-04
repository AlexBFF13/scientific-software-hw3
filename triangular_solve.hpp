#ifndef triangular_solve_hpp
#define triangular_solve_hpp

#include <cassert>

#include "matrix.hpp"
#include "matmul.hpp"

namespace tws {

// Cut-off of the recursions (trsm_ll_v2 here, lu_v3/lu_v4 in lu.hpp):
// at or below this size, the simple version is used.
const int recursion_cutoff = 64;

/**
 * Solves the triangular system L*X = B, where L is a unit lower triangular
 * matrix. The solution X is stored in B.
 * 
 * Initial version of the triangular solve provided by the assistants.
 * NOTE: do not change this function.
 */
template <typename T>
void trsm_ll_v1(const matrixview<T> L, matrixview<T> B)
{
    int n = L.num_rows();
    int m = B.num_columns();

    for (int j = 0; j < m; ++j) {
        for (int k = 0; k < n; ++k) {
            // Note: we assume that the diagonal of L is equal to 1.
            // so we don't need to divide by L(j, j).
            // B(k, j) = B(k, j) / L(k, k);
            for (int i = k + 1; i < n; ++i) {
                B(i, j) -= L(i, k) * B(k, j);
            }
        }
    }
}

/**
 * Solves the triangular system L*X = B, where L is a unit lower triangular
 * matrix. The solution X is stored in B.
 * 
 * Optimized version of the triangular solve using recursion.
 */
template <typename T>
void trsm_ll_v2(const matrixview<T> L, matrixview<T> B)
{
    assert(L.num_rows() == L.num_columns());
    assert(L.num_rows() == B.num_rows());

    int n = L.num_rows();
    int m = B.num_columns();

    // Base case: small system, solve with the simple version.
    if (n <= recursion_cutoff) {
        trsm_ll_v1(L, B);
        return;
    }

    // Split the rows in two halves: n = n1 + (n - n1).
    //   [ L00   0  ] [ X00 ]   [ B00 ]
    //   [ L10  L11 ] [ X10 ] = [ B10 ]
    int n1 = n / 2;
    matrixview<T> L00 = L.submatrix(0, n1, 0, n1);
    matrixview<T> L10 = L.submatrix(n1, n, 0, n1);
    matrixview<T> L11 = L.submatrix(n1, n, n1, n);
    matrixview<T> B00 = B.submatrix(0, n1, 0, m);
    matrixview<T> B10 = B.submatrix(n1, n, 0, m);

    // 1. L00 * X00 = B00             -> B00 now holds X00
    trsm_ll_v2(L00, B00);
    // 2. B10 <- B10 - L10 * X00      (alpha = -1, beta = 1)
    matmul_blocks(L10, B00, B10, T(-1), T(1));
    // 3. L11 * X10 = B10             -> B10 now holds X10
    trsm_ll_v2(L11, B10);
}

}  // namespace tws

#endif