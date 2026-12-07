# HW3 log book: the LU factorization

> Start every work session by reading **Status** and **Next step**. End it by updating them and adding a line to the **Session log**. When a step is finished, add its block to **Step recaps (for the oral)**.

## Key facts

- **Deadline: Tuesday 8 December 2026, 14:00** (Toledo). The sheet's date wins over the Toledo schedule's "03/12".
- **Zip name:** `hw3_bienfet_alexandregatien_r0995723.zip`
- **Zip contents:** at least `lu.hpp`, `triangular_solve.hpp`, `test_lu.cpp`, `time_lu.cpp`, `Makefile`, plus any other code you wrote (`matmul.hpp`, BLAS/LAPACK interface header), the report PDF, `time_spent.txt` (one number only). **No** `.o`, executables, LaTeX auxiliary files, twsmatrix.
- **Report:** from the template `hw3_bienfet_alexandregatien_r0995723.tex` (renamed from the Toledo download; the name and machine fields are still placeholders). Telegram style is fine. Cite other sources and generative AI use under "Other sources".
- **Fixed:** function signatures; `lu_v1` and `trsm_ll_v1` ("do not change this function").
- **Must compile and run on the department PCs.** Timings there, with no other users (check with `htop`). State the machine name in the report. HW2 timings were on kortrijk (Xeon E-2224G, L2 256 KiB, L3 8 MiB, peak 75.2 GFLOP/s): use the same machine so the cache sizes from HW2 carry over.
- No external libraries apart from BLAS/LAPACK, no test frameworks.
- Check the Toledo discussion board: clarifications count as part of the assignment (last year: rectangular matrices and parallel BLAS were clarified there).

## What is asked

| item | file | what |
| --- | --- | --- |
| `lu_v2` | `lu.hpp` | `lu_v1` with better cache usage (one "relatively straightforward" change) |
| `trsm_ll_v2` | `triangular_solve.hpp` | recursive forward substitution for $LX = B$, $L$ unit lower triangular; derive the block formulas first (Q3) |
| `lu_v3` | `lu.hpp` | recursive LU with pivoting (sheet §2.2, 6-step version), using `matmul_blocks` and `trsm_ll_v2` |
| `lu_v4` | `lu.hpp` | `lu_v3` with BLAS calls for the matmul and the triangular solve (own `extern "C"` interfaces, no CBLAS) |
| `lu_lapack` | `lu.hpp` | wrapper around the LAPACK LU routine; same signature as `lu_v1`; Fortran is 1-based (footnote 2) |
| timing | `time_lu.cpp` | method name from the command line; n = 8, 16, ..., 128, then 256, 384, ..., 2048; prints `n time gflops`; optimized build |
| tests | `test_lu.cpp` | runs all tests with no arguments, prints the results |
| float | all | every version also works for `float`; add float tests |

All versions must handle what `lu_v1` handles: **rectangular** m × n matrices (not only square), and `ipiv` of size min(m, n).

Report: Q1 cost of LU, F1 plot + v2→v3, v3→v4, v4→lapack + anomalies, Q2 the `lu_v2` change explained in detail (HW2-style: repeat the explanation, don't refer to HW2), Q3 trsm formulas, Q4 runtime share of the base-case LUs in `lu_v4` at n = 512, n_b = 64 (+ extra: effect of n_b), Q5 testing, Q6 float changes.

## Things to watch

**This year vs last year.** Last year's sheet asked for a *blocked* LU, and the 2025 feedback says iterative beats recursive. This year's sheet says **recursive** for both `trsm_ll_v2` ("made more efficient with recursion") and `lu_v3` ("a recursive version"). Follow this year's sheet. `summaries/06-linear-algebra.md` §4.3 still has the old advice ("iterative preferred"): ignore that bullet for this homework, or check the forum.

From the starter files:

- `Makefile`: compiler flags are in `CPPFLAGS` (not `CXXFLAGS`), there are **no optimization flags** and no `time_lu` / `test_lu` targets yet. It links `-lblas -llapack`. Timing builds need `-O3 -march=native -DNDEBUG`: the graders check the Makefile.
- `matmul.hpp`: the provided `matmul_blocks` (nb = 128, jki inside the block). The sheet allows swapping in your own from HW2: your call.
- `run_all_code.cpp` only checks that things compile and run: real tests are still needed. It passes the 3×3 `A` (already factored) to the trsm calls, so it says nothing about correctness.
- `plotdata.txt` is placeholder data for the template: all 5 curves plot the same file.

From the 2025 feedback (apply it):

- **No allocations in the method bodies** (LAPACK's `getrf` needs no workspace either). Views of A, not copies.
- **Reuse** earlier versions: `lu_v2` as the base case of `lu_v3`/`lu_v4`, `trsm_ll_v1` as the base case of `trsm_ll_v2`, `matmul_blocks` inside `lu_v3`. No duplicated code between `lu_v3` and `lu_v4`, nor in the test and timing code.
- **Pivoting**: don't apply each swap to the whole matrix while factoring the small panel; factor the panel, then apply the permutation to the rest. Remember the ipiv indices of the lower half are relative to the sub-block.
- **Q4 pitfall**: the base-case panels are tall (all rows below), not n_b × n_b. Estimate using flop **rates from your own plots** (HW2 and HW3), not a made-up ratio.
- **Parallel BLAS**: if `lu_v4`/`lu_lapack` go above single-core peak, BLAS runs multithreaded. Force it sequential (`OMP_NUM_THREADS=1` / `OPENBLAS_NUM_THREADS=1`, ES6) or say so in the report.
- **Testing**: don't compare against another pivoted LU (not unique). Check $\|PA - LU\|_F / \|A\|_F$ against a tolerance tied to $\epsilon_{mach}$ and n; several shapes (square, tall, wide, n = 1, sizes around n_b) and matrix types. Sheet hint: build a matrix that needs no pivoting by applying P to A.
- **F1 anomalies**: discuss every one. Expected shape: v1 worst; v2 better but drops when the matrix leaves L2/L3 (say at which n, and which cache); v3 flat (blocking removes the drop: say which); v4 above v3; lapack best.

From the HW2 feedback this year:

- One **reusable timing function** (grader's comment on HW2). Repetitions tuned to n, warm-up, min or median.
- LU overwrites A: each repetition needs a fresh copy of A, and that copy must stay **outside** the timed region.
- `lu_v1` at n = 2048 is about $\frac23 n^3 \approx 5.7$ GFLOP: several seconds per run, so few repetitions for large n.

Float (Q6): BLAS/LAPACK have separate `s...` and `d...` routines. ES6 `ex3_gemm.cpp` picked between them with `if constexpr`; tolerances in the tests must use float's $\epsilon$.

## Theory to (re)read

- `summaries/06-linear-algebra.md` §4 (plain and recursive LU, flop count, HW3 pitfalls), §3 (BLAS/LAPACK names and calling), §1.2 (blocking)
- `summaries/ex06-mixing-languages.md`: `extern "C"`, trailing underscore, pass by address, `dtrsm`, `dgemm`, `if constexpr` for float, `OMP_NUM_THREADS`
- `Exercise_sessions/exercise_session6/lapack.h`: your `dtrsm_`, `dgemm_`, `sgemm_` declarations to start from
- `summaries/hw2-explained.md` and `Homeworks/hw2/ANOTES.md`: loop order vs column-major (Q2 reuses this), kortrijk caches and peak, the timing setup
- `summaries/04-testing-timing.md`: relative error, residual tests, timing
- `Feedback/feedback HW3.pdf`: last year's version of these questions

## Status

- **Set up 2026-11-30.** Toledo files in this folder, "(1)" suffixes removed from the names; the template `.tex` renamed to the submission name. The starter code builds and runs locally (MSYS2 g++ 16.2, reference `-lblas -llapack` from `C:/msys64/ucrt64/lib`), only unused-parameter warnings from the empty stubs. Local BLAS is the slow reference one: fine for tests, timings go on kortrijk.
- **`lu_v2` done 2026-11-30** (AI-written on request, see recap below). Identical to `lu_v1` (max diff 0, same ipiv) on 1×1, 1×5, 5×1, 7×7, 50×50, 80×30, 30×80, 200×200, 301×157, in `-O0 -g` and `-O3 -march=native -DNDEBUG`. Laptop, `-O3`: n = 256: v1 0.21 → v2 2.9 GFLOP/s; n = 1024: v1 0.095 → v2 2.5 GFLOP/s (×26). Laptop only: the report numbers come from kortrijk.

- **`trsm_ll_v2` done 2026-11-30** (AI-written on request, recap below). Residual $\|LX - B\|_F / (\|L\|_F \|X\|_F)$ ≤ 0.39 ε for n ∈ {1, 2, 63, 64, 65, 100, 128, 129, 257, 600} × m ∈ {1, 7, 150}, in `-O0 -g` and `-O3 -march=native -DNDEBUG`. L taken from `lu_v2` of a random matrix (|l| ≤ 1), with the upper part of A still in place (must be ignored). **For `test_lu.cpp`:** a residual summed in the same k-order as the solve comes out exactly 0 (rounding is symmetric, so the partial sums cancel exactly); sum it in a different order, or don't be surprised by 0.

- **Steps 4-8 done 2026-11-30** (AI-written on request; user asked for the simplest options, HW2/lecture code reused): `lu_v3`, `lu_v4` (shared `lu_recursive`), `lu_lapack`, new `blas_lapack.hpp` (own `extern "C"` + wrappers), `time_lu.cpp` (HW2 timing structure), `test_lu.cpp` (HW2 test structure). `test_lu`: 144/144 OK in `-O0 -g` and `-O3 -march=native -DNDEBUG` (LU residuals ≤ ≈ 1.6e-15, trsm ≈ 1e-17). Mutation check: removing step 2, step 6, the `+= n1` shift, or the swap itself → 17 to 90 FAIL lines each, so the tests catch these bugs. `time_lu` and `run_all_code` build and run (format checked, no timings). Double only: float is step 9.
- **Critical review 2026-11-30, code fixes applied** (on request, code items 1-8 only): `lu_lapack` returns at once for a 0×0 matrix again (LAPACK rejects lda = 0, `lu_v1` handles it); `test_lu` now factors every matrix as a **view inside a larger matrix** (ldim = m + 3), so a wrong leading dimension in a BLAS/LAPACK call is caught (checked: `lda = num_rows()` → 28 FAIL). 144/144 OK in both builds. Open from the review: Makefile (user), float (step 9), `OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1` for the timings, zip without executables; for the report: v2/v3/v4 coincide for n ≤ 64 (F1), recursive because this year's sheet says so, hot cache stated, Q5 = LAPACK's own test ratio + |L| ≤ 1 check, Q4 tall panels.
- **Makefile written by Claude on request (2026-11-30)**, from the HW2 Makefile: stops with an error if `MATRIXLIBRARY` is unset (no local path), `CXXFLAGS = -std=c++20 -Wall -Wextra -pedantic -O3 -march=native -DNDEBUG`, `LIBS = -llapack -lblas`, `HEADERS` with `blas_lapack.hpp`, targets `all` (run_all_code, time_lu, test_lu) and `clean`. Tested on a scratch copy: builds without warnings, `test_lu` all passed, `run_all_code` runs, error message without `MATRIXLIBRARY`, `clean` removes the executables.

- **Step 9 (float) done 2026-11-30** (AI-written on request) + 3 review fixes: `lu_v2` swaps column by column, fixed-seed test matrices, one `recursion_cutoff` constant. `test_lu`: 288/288 OK (double + float) in the Makefile build and `-O0 -g`; two runs give identical output; worst float LU residual 9.4e-7 ≈ 8 ε_float; `lu_v2` still bit-identical to `lu_v1` (double and float); dropping the final L swaps of `lu_v2` → 62 FAIL. **All code items 1-9 done.**

- **Review fixes 2026-12-06** (AI-written on request, after comparing the code with a classmate's solution, code only): (1) **Makefile** split in `CXXFLAGS` (shared) + `OPTFLAGS = -O3 -march=native -DNDEBUG` (`time_lu`) + `TESTFLAGS = -O2 -march=native` (`test_lu`, `run_all_code`: asserts on), `.PHONY`; (2) one **method list** at the end of `lu.hpp` (`tws::lu_fn<T>`, `lu_names`, `lu_methods<T>`), used by `test_lu` and `time_lu` (no duplicated list); (3) `test_lu` fills the 3 **padding rows** below the view with a marker (123) and checks them after the call ("wrote outside A"); (4) `time_lu` fills A from `std::mt19937 gen(n)`: the same matrix for every method at a given n (old `tws::randomize` timings stay valid); (5) comment in `getrf`: its asserts catch programming errors, active in the test build. Checked: `make` builds all 3 without warnings, `test_lu` 288/288 OK with asserts on, `run_all_code` runs, `time_lu lu_v4` finds the method, unknown name → exit 1, `make clean` works. Then (6) test sizes 63 (trsm and LU) and 131×77 (LU) added: **360/360 OK** with asserts on.

## Next step

Report: Q1, Q2, Q3, Q5, Q6 drafted 2026-12-06 (AI-written on request, option b: Claude drafts and explains each sentence; Q2 still has a red TODO for F1). Next: F1 and Q4 after the kortrijk timings. Before that, on kortrijk: copy the files, `make`, `./test_lu`, then the timings for the 5 methods with `OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 ./time_lu lu_vX > lu_vX.txt` (one at a time, nobody else on the machine: `htop`).

Planned order after that: `trsm_ll_v2` (derive Q3 formulas first) → `test_lu.cpp` skeleton → `lu_v3` → BLAS interfaces + `lu_v4` → `lu_lapack` → Makefile targets → `time_lu.cpp` → timings on kortrijk → float → report.

## Session log

- 2026-11-30: setup (files renamed, this log, starter build checked).
- 2026-11-30: all HW3 material read (sheet, 2025 feedback HW2/HW3, own HW2 feedback, L6 slides + transcript, ES6). Workflow agreed: the user names a step, Claude explains every detail simply, then implements it. `lu_v2` written by Claude on request and checked against `lu_v1`. `trsm_ll_v2` written by Claude on request (+ `#include "matmul.hpp"` in `triangular_solve.hpp`), residual checked; from now on only residual checks, no timings (user). Steps 4-8 written by Claude on request, then simplified at the user's request ("as simple as possible, same code as HW2 or the lecture"): runtime `bool use_blas` instead of a template + `if constexpr`, HW2 timing and test structure, 0×0 guard in `lu_lapack` dropped (restored after the review). Later the same day: critical review, review fixes (0×0 guard, view test), Makefile written by Claude on request, step 9 (float) and 3 more review fixes (column-wise swaps in `lu_v2`, fixed seed, one cut-off constant), all AI-written on request.

- 2026-12-01: `summaries/hw3-explained.md` written on request (hw2-explained layout): task, theory, code function by function, Part 4 = what each report question needs (no answer text), 16 oral questions. Update Part 4 after the report and the kortrijk timings. Then, on request: `lu_recursive` switched from a runtime `bool use_blas` argument to a template parameter + `if constexpr` (AI-written); `test_lu` 288/288 OK in `-O3 -march=native -DNDEBUG` and `-O0 -g`, `run_all_code` and `time_lu` build without warnings. Then, on request: column-by-column swaps removed from `lu_v2` (back to `lu_v1`'s row swap; loop swap, multipliers first and `a_jk` kept): 288/288 OK in both builds, `lu_v2` still bit-identical to `lu_v1` on 9 shapes, double and float.

- 2026-12-06: on request, the code (not the report) compared with a classmate's HW3 (read-only clone in the scratchpad). Own strengths: column-wise `apply_row_swaps`, separate BLAS wrappers, `|L| ≤ 1` check, adaptive timing, comments. Fixes taken over as general practice (no code copied): asserts on in the test build, one shared method list, padding check, same seed per n in the timings. All applied (AI-written on request), Makefile included; `summaries/hw3-explained.md` updated to match (3.1.7 new, 3.3.3, 3.5.1, 3.5.3, 3.6.4, 3.8, Q5).
- 2026-12-06: Q5 (testing) and Q6 (float) drafted in the `.tex` on request while kortrijk ran (option b); code names with `<>` in `	exttt` (no T1 fontenc: a bare `<` prints as ¡).
- 2026-12-06: Q5/Q6 checked against the HW3 feedback, L4 slides 7-8 and the code (on request): Q5 now says why norm-wise (not element-wise) relative error, why the tolerance scales with the size (sums of ≤ min(m,n) products, small growth), backward error for both checks; numbers re-measured locally (360/360, worst LU residual 1.9e-15 ≈ 9ε double, 9.3e-7 ≈ 8ε float); mutation check rerun on the current code (step 2, step 6, `+= n1`, lda in the gemm wrapper → 42, 42, 62, 32 FAIL); the old 'final swaps of L' mutation dropped (that code left `lu_v2` on 12-01). Q6 unchanged. Then, on request, Q5/Q6 condensed to bullet lists (sheet: "telegram style writing suffices"; no length limit in the sheet or template, only F1 asks "one or two sentences"), every argument kept. Sheet, template and starter files checked for hidden instructions: none.
- 2026-12-06 (late): critical review of the full report (on request; no `.tex` edits) against the sheet, 2025 feedback HW1-3, own HW2 report/feedback, course and a classmate's HW3 report (aalst). Open: Practical info placeholders (name, machine, Other sources/AI use, `time_spent.txt` missing); F1 linear x-axis hides the n ≤ 128 anomalies (use log2 x), no caption/label/peak line, no timing-setup line; undiscussed anomalies: n = 128 dip of v2/v3/v4, v4/lapack flat 384→512; "lapack slowest for n ≤ 32" wrong (only n ≤ 24); Q5 text says error ~ min(m,n)ε but tolerance uses max(m,n), and "no element-wise guarantee" imprecise (bound is relative to |L||U|); Q2 optional: TLB (as in HW2) and "arithmetic intensity". Checked OK: Q1 formulas, Q3, Q4 numbers (9.8 %, 35 %), Q6, all F1/Q2 numbers vs the .txt data except the n ≤ 32 one; `-fopt-info-vec` locally: v2 update 32 B vectors, v1 inner loop 16 B only.
- 2026-12-06 (late, 2): all review findings fixed in the `.tex` on request (AI-written): name, machine (kortrijk + specs), Other sources in HW2 style (lscpu/getconf, Intel manual STLB, BLAS/LAPACK/OpenBLAS + netlib docs, twsmatrix, provided `matmul_blocks`, Higham Thm 9.3; AI use: theory summary, first versions of all code, machine, report drafts), `time_spent.txt` = 16; F1: log₂ x-axis, peak line, caption + `fig:F1`, timing-setup paragraph, bullets tightened (6.6×, HW2 blocks ≈ 10 GFLOP/s), 72-120 with v4 evidence, n ≤ 24, new n = 128 dip bullet (hypothesis), 512 plateau of v4/lapack; Q1 "same leading-order cost"; Q2 TLB + arithmetic intensity 1/8; Q3 cost n²m; Q4 rate = v2 at n = 512 (8.2); Q5 Higham element-wise bound, min vs max tolerance explained, singular matrices not tested. PDF recompiled (7 pages, no warnings). To confirm by the user: kortrijk + htop check, OpenBLAS on kortrijk, AI-use wording, mention of the classmates' work.
- 2026-12-06 (late, 3): report rewritten on request to the graders' level, not an expert's (AI-written): a sentence stays only if the sheet asks for it, the feedback expects it, or it is verified. 7 → 5 pages. Cut: set arithmetic per n (associativity never checked on kortrijk), TLB, prefetcher, register sentence, Higham γ, Q1 rectangular, Q3 cost, Q4 self-check, most numbers (point at Figure 1 instead). Other sources reduced to lscpu + libraries (getconf, Intel manual, netlib, Higham, -fopt-info removed). The cut material is in `summaries/hw3-explained.md` Part 4, "Cut from the report", for the oral. PDF recompiled, no warnings.
- 2026-12-06: report started. Q1 written in the `.tex` on request (option b): $\frac23 n^3$ from $\sum 2p^2$, lower-order terms named, same count for all versions, rectangular $mn^2 - n^3/3$.

## Step recaps (for the oral)

### `lu_v2` (2026-11-30)

Built: `lu_v1` with the i and k loops of the update swapped, so the inner loop walks down columns. Same flops ($\frac23 n^3$), same result bit for bit, same ipiv.

- **k outer, i inner in the update** → `A(i, k)` and `A(i, j)` walk down a column: contiguous in column-major, so every 64-byte cache line (8 doubles) is used completely (**spatial locality**), and the loop can be vectorized. In `lu_v1` the inner k loop jumped `ldim` doubles each step: one cache line per element, 7/8 of it unused.
- **Multipliers in their own loop first** → after the swap, column k = j+1 already needs every multiplier `A(i, j)`, so the whole column must be divided before the update starts. (Also a contiguous column walk.)
- **`a_jk = A(j, k)` in a local const** → fixed during the inner loop, like `t = B(p, j)` in reordered matmul: it stays in a register, and the compiler doesn't have to worry that the stores to `A(i, k)` change it.
- **Division kept, not multiplication by 1/A(j,j)** → same rounding as `lu_v1`, so the result is identical; it is only $O(n^2)$ work anyway.
- **Pivot search unchanged** → it already walks down column j.
- **Row swap unchanged (row-wise, as in `lu_v1`)** → about $n^2$ memory accesses against $\frac23 n^3$ flops: a few percent at most; the sheet asks for one simple change and the 2025 feedback expects the loop swap ("no penalty" for row-wise swaps). History: column-by-column swaps were added 2026-11-30 and **removed again 2026-12-01 on request** (extra complexity, no points). Inside `lu_v3`/`lu_v4`, `lu_v2` only sees its 64-column panel, so its swaps don't reach the rest of the matrix.
- Same pattern as HW2 naive → reordered: same flops, only the memory access order changes.

### `trsm_ll_v2` (2026-11-30)

Built: recursive forward substitution for $LX = B$ ($L$ unit lower triangular, $n \times n$; $B$ is $n \times m$, overwritten by $X$). Split the rows in half ($n_1 = n/2$):

$$\begin{pmatrix} L_{00} & 0 \\ L_{10} & L_{11} \end{pmatrix} \begin{pmatrix} X_0 \\ X_1 \end{pmatrix} = \begin{pmatrix} B_0 \\ B_1 \end{pmatrix} \Rightarrow \begin{cases} L_{00} X_0 = B_0 \\ L_{11} X_1 = B_1 - L_{10} X_0 \end{cases}$$

(Q3 formulas.) Three steps: solve the top half (recursive), update the bottom half with one matmul, solve the bottom half (recursive).

- **Recursion until n ≤ 64, then `trsm_ll_v1`** → reuse, no duplicated code (2025 feedback). A 64×64 block of L is 32 KiB: it stays in L1/L2 while v1 runs over all m columns of B. v1's own loop order (j, k, i: inner loop down a column) is already contiguous.
- **Why it is faster than v1 for large n** → v1 streams the whole L ($n^2/2$ values) once per column of B: for large n, L doesn't fit in cache, so it is reloaded m times. The recursive version moves almost all flops into `matmul_blocks`, where each block is reused while in cache (**temporal locality**). Flops are the same: $n^2 m$ (the matmul does $2 \cdot n_1 (n-n_1) m$ of them).
- **`matmul_blocks(L10, B0, B1, -1, 1)`** → $B_1 \leftarrow 1 \cdot B_1 + (-1) L_{10} X_0$, in place, no temporary matrix. `T(-1)`, `T(1)` so the same code works for float later.
- **Views, no copies** → `submatrix` returns a view (pointer + sizes + ldim); no allocation in the function (2025 feedback: none of the methods needs to allocate).
- **Split the rows of L, not the columns of B** → the columns of B are independent problems; `matmul_blocks` blocks them internally anyway.
- **asserts** (L square, rows match) → catch wrong calls in debug builds, removed by `-DNDEBUG` for timings.
- **Upper part and diagonal of L never read** → so it works directly on the LU-factored A in `lu_v3`, where U sits above the diagonal.
- Cut-off 64 = the sheet's Q4 value; it is a tuning parameter (smaller: more flops in the fast matmul, but smaller matmuls and more calls).

### `lu_v3` and `lu_v4` (2026-11-30)

Built: one recursive function `lu_recursive<use_blas>(A, ipiv)` following the sheet's 6 steps; `lu_v3` calls `lu_recursive<false>` (own `trsm_ll_v2` + `matmul_blocks`), `lu_v4` `lu_recursive<true>` (BLAS `dtrsm` + `dgemm`). Split on the columns: $n_1 = \min(m,n)/2$.

- **One shared function, a template parameter `bool use_blas` + `if constexpr`** (changed 2026-12-01 from a runtime `bool` argument, on request) → no duplicated code between v3 and v4 (2025 feedback); the choice is made at compile time, each instantiation has only its own branch. `use_blas` before `T` so that `T` is deduced from A. A runtime `if` would cost the same in practice (once per call, next to the matmul).
- **Left panel = all m rows, factored recursively first** → the pivot is searched in the whole column, not only in the top block (sheet: "only the first $n_1$ rows" is the naive mistake).
- **Swaps applied after the panel, not during it** → the base case `lu_v2` only swaps inside its own panel columns; the right part gets all swaps at once (step 2). 2025 feedback: swapping the whole matrix inside the small LU reduces the effect of blocking.
- **`apply_row_swaps` column by column** (k outer, i inner) → stays inside one column at a time (column-major); 2025 feedback recommends this.
- **Pivots of the lower call `+= n1`** → that call works on the view starting at row $n_1$, so its indices count from there; step 6 uses them before the shift (L10 is a view starting at the same row).
- **Base case `lu_v2` when min(m,n) ≤ 64** → reuse; the base-case blocks are **tall panels** (all rows below), important for Q4.
- **Rectangular for free** → split on min(m,n); the right part and A11 keep whatever shape is left; base case handles any shape.
- **Views only, no allocation** → `submatrix` / `subvector` (2025 feedback: LAPACK `getrf` needs no workspace either).
- **BLAS through own wrappers** (`blas_lapack.hpp`: `extern "C"` declarations + `trsm_ll_blas`, `matmul_blas`, `getrf` taking tws views) → as in ES6, no CBLAS (2025 feedback), sizes checked in one place.

### `lu_lapack` (2026-11-30)

Calls `getrf` (→ `dgetrf_`), then `ipiv[i] -= 1`: Fortran counts rows from 1 (sheet footnote 2). `dgetrf` needs no workspace query. Info checked with an assert (< 0: illegal argument). **Assert, not exception** → a strided `ipiv` or an illegal argument is a programming error, not bad data; the asserts are on in the test build, off (`-DNDEBUG`) in the timing build. Same output as `lu_v1` (L and U in A, 0-based ipiv). Not for 0×0 matrices (LAPACK rejects lda = 0).

### `time_lu.cpp` (2026-11-30)

Built: the HW2 `time_matmul.cpp` structure in one reusable function `time_lu_method(lu, A)` (HW2 grader's comment).

- **Function pointer `lu_fn`** → one timing function for all 5 methods; the method is looked up by name in the shared list at the end of `lu.hpp` (2026-12-06), the same list `test_lu` uses → written once, every timed method is also tested.
- **Matrix from `std::mt19937 gen(n)`** (2026-12-06, was `tws::randomize`) → the same matrix for every method at a given n: fair comparison. LU time barely depends on the values, so older timings stay valid.
- **Warm-up 0.5 s** → CPU clock up (2025 feedback: too short warm-ups gave low speed at small n).
- **Several calls per timed block (≥ 10 µs), each on its own copy of A** → LU overwrites A, so a call needs fresh input; the copies are refreshed **before** the clock starts, so copying isn't timed. 10 µs ≫ clock resolution (1 ns on Linux) and keeps the copies few enough to stay in cache (hot cache: each copy was just written).
- **Budget 1 s per n, at least 3 blocks** → many samples for small n, few for large n (`lu_v1` at n = 2048 takes seconds per call).
- **Minimum** → noise only adds time.
- **$\frac23 n^3$ flops** for every method (Q1) → GFLOP/s compares times fairly.
- **Sizes**: 8..128 step 8, then 256..2048 step 128 (sheet). Output `n time gflops` with a header line (for pgfplots).
- **Parallel BLAS**: run with `OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1` (single core), or say it in the report.

### `test_lu.cpp` (2026-11-30)

Built: the HW2 `test_matmul.cpp` structure: one function per check, one line per case, `all tests passed` + exit code 0/1.

- **Relative residual $\|PA - LU\|_F / \|A\|_F$, not a comparison with another LU** → pivoted LU need not be unique (2025 feedback); a backward error is what LU guarantees.
- **Tolerance $10 \max(m,n)\,\epsilon$** → rounding error of a sum of n terms grows like $n\epsilon$; 10 = safety margin; relative, tied to $\epsilon_{mach}$ (2025 feedback). Measured: ≈ 10 ε at 300×300.
- **$|L(i,j)| \le 1$** → proves partial pivoting is really done (the residual alone would also accept an LU without pivoting on a random matrix).
- **3 matrix types**: random; zero diagonal (pivoting forced); "no pivoting" = PA with P from LAPACK (sheet hint) → `ipiv[j] = j` must come out.
- **10 shapes**: 1×1, 1×7, 7×1, 63, 64 and 65 (around the cut-off), 300 (several recursion levels), 300×120 and 120×300 (tall, wide), 131×77 (odd: uneven halves at every level). 63 and 131×77 added 2026-12-06.
- **Triangular solves tested separately** (v1, v2, BLAS; n = 1, 63, 64, 65, 300; 1 and 50 right-hand sides) → locates errors (2025 feedback: tests that narrow down the source).
- **Residuals with plain loops** → independent of the code under test. `apply_row_swaps` is reused: `lu_v1` (which doesn't use it) passing validates it.
- **Mutation check** (2026-11-30): removing step 2, step 6, the `+= n1` shift, or the swap → many FAIL lines: the tests do catch real bugs.
- **Views as input** (ldim = m + 3) → a wrong leading dimension in a BLAS/LAPACK call is caught (checked: 28 FAIL).
- **Padding rows checked** (2026-12-06): the 3 rows below the view hold a marker (123) and must be unchanged after the call → catches writes outside the view, which the residual can't see (it only reads inside the view).
- **Asserts on** (2026-12-06): built with `TESTFLAGS = -O2 -march=native`, no `-DNDEBUG` → the size, stride and `info` asserts can fire during the tests.
- **Fixed seed** (`std::mt19937 gen(2026)` + `std::normal_distribution`, lecture 9: engine vs distribution) → the same matrices every run, so a failure can be reproduced; `tws::randomize` takes a new seed from `std::random_device` each time.
- **double and float**: the same test functions as templates, `test_all<double>` and `test_all<float>`; tolerances with `std::numeric_limits<T>::epsilon()`; residuals accumulated in double so the check adds no float rounding of its own.

### float support, step 9 (2026-11-30)

- **Own code needed no change** → `lu_v1`-`lu_v3`, `trsm_ll_v2`, `matmul_blocks`, `apply_row_swaps` were already templates on T; `T(-1)`, `T(1)` give the right type for the matmul coefficients.
- **BLAS/LAPACK: separate routines per type** → `dtrsm_`/`strsm_`, `dgemm_`/`sgemm_`, `dgetrf_`/`sgetrf_` declared in `blas_lapack.hpp`; the wrappers became templates that pick the routine with `if constexpr (std::is_same_v<T, double>)` (same as ES6 `ex3_gemm.cpp`). `if constexpr` is decided at compile time and the other branch is not compiled: with a plain `if`, the `dgemm_` call would get a `float*` and not compile.
- **`static_assert`** → a clear compile error for any other type (int, complex).
- **Tests**: everything run again for float, tolerance $10 \max(m,n)\,\epsilon_{float}$ ($\epsilon_{float} \approx 1.2 \cdot 10^{-7}$): measured ≤ 9.4e-7 ≈ 8 ε.
- **Timings stay double** (sheet: all but the last question assume double).

### Makefile: two builds (2026-12-06)

- **`CXXFLAGS = -std=c++20 -Wall -Wextra -pedantic`** for every program → the shared part written once.
- **`OPTFLAGS = -O3 -march=native -DNDEBUG`** only for `time_lu` → full speed, AVX2/FMA, asserts removed (graders check the timing flags).
- **`TESTFLAGS = -O2 -march=native`** for `test_lu` and `run_all_code` → asserts stay on, so the tests also check sizes, stride and LAPACK's `info`; `-march=native` runs the same vectorized code as the timing build.
- **`$(MATRIXLIBRARY)`**, `ifndef` error if unset; `-llapack -lblas` after the source (LAPACK uses BLAS); headers as prerequisites; `.PHONY: all clean`.
- Debug build: `make -B test_lu TESTFLAGS="-O0 -g"`.

### One cut-off constant (2026-11-30)

`const int recursion_cutoff = 64;` in `triangular_solve.hpp` (included by `lu.hpp`), used by `trsm_ll_v2` and `lu_recursive` → one place to tune $n_b$ (Q4 extra), no duplicated magic number.
