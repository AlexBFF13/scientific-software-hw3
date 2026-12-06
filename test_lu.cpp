#include <algorithm>
#include <cmath>
#include <iostream>
#include <limits>
#include <random>
#include <string>

#include "twsmatrix.hpp"
#include "lu.hpp"

// Tests the triangular solves with the relative residual
// ||L*X - B||_F / (||L||_F ||X||_F), and the LU methods with
// ||P*A - L*U||_F / ||A||_F, for double and float. Not against another
// pivoted LU: that result is not unique. Residuals are computed with plain
// loops (in double, also for float), independent of the code under test.

template <typename T>
using trsm_fn = void (*)(const tws::matrixview<T>, tws::matrixview<T>);

// Random engine with a fixed seed: every run uses the same test matrices,
// so a failure can be reproduced (tws::randomize uses a new seed each time).
std::mt19937 gen(2026);

// Fills A with entries from a standard normal distribution.
template <typename T>
void fill_random(tws::matrix<T>& A)
{
    std::normal_distribution<T> d(0., 1.);
    for (int j = 0; j < A.num_columns(); ++j) {
        for (int i = 0; i < A.num_rows(); ++i) {
            A(i, j) = d(gen);
        }
    }
}

// Test matrix of size m x n:
// "random"        normal random entries
// "zero diagonal" random with A(i, i) = 0, so pivoting is needed
//                 (not for 1 x 1: that would be the zero matrix)
// "no pivoting"   P*A with P from LAPACK (sheet hint): the largest element of
//                 each column is already on the diagonal, so ipiv[j] = j
template <typename T>
tws::matrix<T> make_matrix(const std::string& type, int m, int n)
{
    tws::matrix<T> A(m, n);
    fill_random(A);
    if (type == "zero diagonal" && m * n > 1) {
        for (int i = 0; i < std::min(m, n); ++i) {
            A(i, i) = 0.;
        }
    }
    if (type == "no pivoting") {
        tws::matrix<T> F = A;
        tws::vector<int> ipiv(std::min(m, n));
        tws::lu_lapack<T>(F, ipiv);
        tws::apply_row_swaps<T>(A, ipiv);
    }
    return A;
}

// Solves L*X = B (L n x n, B n x m) and checks the relative residual.
// L comes from lu_v2 of a random matrix (|l| <= 1), with U still above the
// diagonal: the solve must ignore it.
template <typename T>
bool test_trsm(const std::string& name, trsm_fn<T> trsm, int n, int m)
{
    const double eps = std::numeric_limits<T>::epsilon();
    tws::matrix<T> F = make_matrix<T>("random", n, n);
    tws::vector<int> ipiv(n);
    tws::lu_v2<T>(F, ipiv);
    tws::matrix<T> B(n, m);
    fill_random(B);
    tws::matrix<T> X = B;
    trsm(F, X);

    // ||L*X - B||_F, ||L||_F and ||X||_F (diagonal of L = 1)
    double res = 0., norm_L = 0., norm_X = 0.;
    for (int j = 0; j < m; ++j) {
        for (int i = 0; i < n; ++i) {
            double s = X(i, j);
            for (int p = 0; p < i; ++p) {
                s += static_cast<double>(F(i, p)) * X(p, j);
            }
            res += (s - B(i, j)) * (s - B(i, j));
            norm_X += static_cast<double>(X(i, j)) * X(i, j);
        }
    }
    for (int j = 0; j < n; ++j) {
        norm_L += 1.;
        for (int i = j + 1; i < n; ++i) {
            norm_L += static_cast<double>(F(i, j)) * F(i, j);
        }
    }
    res = std::sqrt(res) / (std::sqrt(norm_L) * std::sqrt(norm_X));

    // rounding error of a sum of n terms grows like n * eps; 10 = safety margin
    const bool ok = res <= 10. * n * eps;  // false if res is NaN
    std::cout << name << " " << n << "x" << n << ", " << m << " rhs"
              << " rel. residual = " << res << (ok ? " OK" : " FAIL") << std::endl;
    return ok;
}

// Factors an m x n test matrix with lu and checks:
// - relative residual ||P*A - L*U||_F / ||A||_F <= 10 * max(m, n) * eps
// - partial pivoting really done: |L(i, j)| <= 1
// - "no pivoting": ipiv[j] = j
// - the 3 padding rows below the view are unchanged
// The matrix is given to lu as a view inside a larger matrix (ldim = m + 3),
// so a method that ignores the leading dimension (e.g. in a BLAS/LAPACK
// call) gives a wrong result, and a write outside the view changes the
// padding rows.
template <typename T>
bool test_lu(const std::string& name, tws::lu_fn<T> lu, const std::string& type, int m, int n)
{
    const double eps = std::numeric_limits<T>::epsilon();
    const int k = std::min(m, n);
    const tws::matrix<T> A = make_matrix<T>(type, m, n);
    const T marker = 123.;  // value of the padding rows
    tws::matrix<T> big(m + 3, n);
    tws::matrixview<T> F = big.submatrix(0, m, 0, n);
    for (int j = 0; j < n; ++j) {
        for (int i = m; i < m + 3; ++i) {
            big(i, j) = marker;
        }
    }
    for (int j = 0; j < n; ++j) {
        for (int i = 0; i < m; ++i) {
            F(i, j) = A(i, j);
        }
    }
    tws::vector<int> ipiv(k);
    lu(F, ipiv);

    // ||P*A - L*U||_F and ||A||_F, with L(i, p) = 0 for p > i and U(p, j) = 0 for p > j
    tws::matrix<T> PA = A;
    tws::apply_row_swaps<T>(PA, ipiv);
    double res = 0., norm_A = 0.;
    for (int j = 0; j < n; ++j) {
        for (int i = 0; i < m; ++i) {
            double s = 0.;
            for (int p = 0; p <= std::min(i, j) && p < k; ++p) {
                s += (p == i ? 1. : static_cast<double>(F(i, p))) * F(p, j);
            }
            res += (PA(i, j) - s) * (PA(i, j) - s);
            norm_A += static_cast<double>(A(i, j)) * A(i, j);
        }
    }
    res = std::sqrt(res) / std::sqrt(norm_A);

    bool pivots_ok = true;
    for (int j = 0; j < k; ++j) {
        if (type == "no pivoting" && ipiv[j] != j) pivots_ok = false;
        for (int i = j + 1; i < m; ++i) {
            if (std::abs(F(i, j)) > 1.) pivots_ok = false;
        }
    }

    bool padding_ok = true;
    for (int j = 0; j < n; ++j) {
        for (int i = m; i < m + 3; ++i) {
            if (big(i, j) != marker) padding_ok = false;
        }
    }

    const bool ok = res <= 10. * std::max(m, n) * eps && pivots_ok && padding_ok;  // false if res is NaN
    std::cout << name << " " << type << " " << m << "x" << n << " rel. residual = " << res
              << (pivots_ok ? "" : " wrong pivots") << (padding_ok ? "" : " wrote outside A")
              << (ok ? " OK" : " FAIL") << std::endl;
    return ok;
}

// All tests for one element type T (double or float).
template <typename T>
bool test_all(const std::string& type_name)
{
    bool all_ok = true;

    // Triangular solves: n around the cut-off nb = 64, and several levels of recursion
    const std::string trsm_names[] = {"trsm_ll_v1", "trsm_ll_v2", "trsm_ll_blas"};
    const trsm_fn<T> trsms[] = {tws::trsm_ll_v1<T>, tws::trsm_ll_v2<T>,
                                tws::trsm_ll_blas<T>};
    for (int f = 0; f < 3; ++f) {
        for (int n : {1, 63, 64, 65, 300}) {
            for (int m : {1, 50}) {
                all_ok = test_trsm<T>(type_name + " " + trsm_names[f], trsms[f], n, m) && all_ok;
            }
        }
    }

    // LU: every method (list in lu.hpp), every matrix type, every shape
    const std::string types[] = {"random", "zero diagonal", "no pivoting"};
    // {m, n}
    const int shapes[][2] = {
        {1, 1}, {1, 7}, {7, 1},      // smallest cases
        {63, 63}, {64, 64}, {65, 65},  // around the cut-off nb = 64
        {300, 300},                    // several levels of recursion
        {300, 120}, {120, 300},        // tall and wide
        {131, 77},                     // odd sizes: uneven halves at every level
    };
    for (int f = 0; f < tws::n_lu_methods; ++f) {
        for (const auto& type : types) {
            for (const auto& s : shapes) {
                all_ok = test_lu<T>(type_name + " " + tws::lu_names[f], tws::lu_methods<T>[f],
                                    type, s[0], s[1]) && all_ok;
            }
        }
    }
    return all_ok;
}

int main()
{
    const bool double_ok = test_all<double>("double");
    const bool float_ok = test_all<float>("float");

    std::cout << "double: " << (double_ok ? "all tests passed" : "some tests FAILED") << std::endl;
    std::cout << "float:  " << (float_ok ? "all tests passed" : "some tests FAILED") << std::endl;
    return (double_ok && float_ok) ? 0 : 1;
}
