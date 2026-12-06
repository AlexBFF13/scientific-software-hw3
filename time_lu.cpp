#include <algorithm>  // std::max, std::min
#include <chrono>     // std::chrono::steady_clock
#include <iostream>
#include <random>     // std::mt19937
#include <string>
#include <vector>

#include "twsmatrix.hpp"
#include "lu.hpp"

using lu_fn = tws::lu_fn<double>;

/**
 * Returns the time (s) of one call of lu on the matrix A: warm-up, several
 * calls per timed block, minimum over the blocks.
 * lu overwrites its input, so every call gets its own copy of A, made before
 * the clock starts.
 */
double time_lu_method(lu_fn lu, const tws::matrix<double>& A)
{
    const double warmup_time = 0.5;   // s: the CPU reaches full clock speed
    const double block_time  = 1e-5;  // s: one timed block lasts at least this (much longer than the clock resolution)
    const double budget      = 1.0;   // s: total timed time (more blocks when calls are fast)
    const int    min_runs    = 3;     // always at least this many timed blocks

    tws::vector<int> ipiv(std::min(A.num_rows(), A.num_columns()));

    // 1. Warm-up; also gives the rough time of one call (copy included).
    tws::matrix<double> work = A;
    int n_warmup = 0;
    double warm_elapsed = 0.;
    const auto warm_start = std::chrono::steady_clock::now();
    do {
        work = A;
        lu(work, ipiv);
        ++n_warmup;
        warm_elapsed = std::chrono::duration<double>(
                           std::chrono::steady_clock::now() - warm_start).count();
    } while (warm_elapsed < warmup_time);
    const double t_call = warm_elapsed / n_warmup;

    // 2. Calls per timed block: enough to fill block_time (1 for large n).
    const int calls_per_block = std::max(1, static_cast<int>(block_time / t_call));

    // 3. Number of timed blocks: fill the budget, at least min_runs.
    const int n_runs = std::max(min_runs,
                                static_cast<int>(budget / (calls_per_block * t_call)));

    // 4. Timed blocks. One copy of A per call, allocated once, refreshed
    //    before the clock starts.
    std::vector<tws::matrix<double>> copies(calls_per_block, A);
    double best = 1e300;
    for (int r = 0; r < n_runs; ++r) {
        for (int c = 0; c < calls_per_block; ++c) {
            copies[c] = A;
        }
        const auto start = std::chrono::steady_clock::now();
        for (int c = 0; c < calls_per_block; ++c) {
            lu(copies[c], ipiv);
        }
        const auto end = std::chrono::steady_clock::now();
        const double t = std::chrono::duration<double>(end - start).count()
                         / calls_per_block;  // seconds per call
        best = std::min(best, t);
    }
    return best;
}

int main(int argc, char* argv[])
{
    if (argc != 2) {
        std::cerr << "Usage: " << argv[0] << " method_name" << std::endl;
        return 1;
    }

    // look the method up by name (list in lu.hpp)
    const std::string name = argv[1];
    lu_fn lu = nullptr;
    for (int f = 0; f < tws::n_lu_methods; ++f) {
        if (name == tws::lu_names[f]) lu = tws::lu_methods<double>[f];
    }

    if (lu == nullptr) {
        std::cerr << "Unknown method: " << name << std::endl;
        return 1;
    }

    // header line
    std::cout << "n time gflops" << std::endl;

    // n = 8, 16, ..., 128, then 256, 384, ..., 2048
    for (int n = 8; n <= 2048; n += (n < 128 ? 8 : 128)) {
        // Random matrix with seed n: every method gets the same matrix for a
        // given n (tws::randomize uses a new seed each time).
        tws::matrix<double> A(n, n);
        std::mt19937 gen(n);
        std::uniform_real_distribution<double> dist(-1., 1.);
        for (int j = 0; j < n; ++j) {
            for (int i = 0; i < n; ++i) {
                A(i, j) = dist(gen);
            }
        }

        const double time = time_lu_method(lu, A);

        // 2/3 n^3 flops for every method (Q1)
        const double gflops = 2. / 3. * n * n * n / time / 1e9;
        std::cout << n << " " << time << " " << gflops << std::endl;
    }

    return 0;
}
