# An OpenBLAS without the allocator's lock (opt-in, experimental)

Dynare.jl runs MCMC chains and the finite differences of the mode search and of the Hessian in parallel Julia tasks, BLAS
on one thread. With the OpenBLAS that Julia ships, more than two tasks hardly help: every `gemm`, `trsm`, `getrf`, ...
call, however small, takes the mutex of the library's buffer allocator (`blas_memory_alloc`, `blas_memory_free` in
`driver/others/memory.c`), and a contended mutex sleeps in the kernel. The lock is decided when the library is compiled:
no setting of the stock library avoids it.

This folder holds what removes it without changing a result. Nothing here is used unless the environment variable
`DYNARE_BLAS` is set; Julia's own library stays the default.

## What it is
1. **OpenBLAS of the version Julia ships (0.3.29 with Julia 1.12), built with `USE_TLS=1` and
   `openblas_tls_nolock.patch`**. With `USE_TLS=1` each thread has its own buffers, but the allocator of 0.3.29 still
   takes a mutex three times per call, only to read whether it is initialised; the patch reads these values without the
   lock (they are written once, before the first use, and read behind a memory fence). `build_openblas_tls.sh` builds it
   with clang and make only (no Fortran compiler), with the kernels compiled without fused multiply-add as in Julia's
   library, and makes `libopenblas64_blas.dylib`: the BLAS and OpenBLAS's own LAPACK routines (`getrf`, `getrs`, `potrf`,
   `trtri`, ...), without the reference LAPACK.
2. **`dgges` from the reference LAPACK 3.12.0** (the registered package `LAPACK_jll`, version 3.12.0 exactly: 3.12.1
   gives other last bits). Julia's library has the same routine, but there it calls the library's internal BLAS, with
   the lock; LAPACK_jll's calls BLAS through libblastrampoline, so the patched one.
3. Everything else stays in Julia's library.

## How to use it
```
git clone --depth 1 --branch v0.3.29 https://github.com/OpenMathLib/OpenBLAS <src>   # the tag of the Julia in use: BLAS.get_config()
OPENBLAS_TAG=v0.3.29 benchmark/blas/build_openblas_tls.sh <src> <out>   # 4 minutes on the M4 (4 jobs), 31 on the Mac Pro (8 jobs)
# benchmark/blas/build/ is ignored by git: a place for <src> and <out>
julia --project=<an environment of its own> -e 'using Pkg; Pkg.add(name = "LAPACK_jll", version = "3.12.0"); using LAPACK_jll; println(LAPACK_jll.liblapack_path)'
export DYNARE_BLAS="<out>/libopenblas64_blas.dylib:<that liblapack path>#dgges"
```
`DYNARE_BLAS` is read once, when Dynare.jl is loaded (`src/blas_library.jl`, `Dynare.forward_blas_libraries`): a list
of libraries separated by `:`, forwarded in their order over Julia's; `path#routine,routine` takes only the named
routines. A file that doesn't exist is an error. `LinearAlgebra.BLAS.get_config()` shows what is loaded.

## What was checked (Apple M4, macOS arm64, Julia 1.12.5, OpenBLAS 0.3.29)
- **The results are bit-identical to those of Julia's library**: the three bits scripts
  (`benchmark/occbin_nkm/check_bits.jl`, `benchmark/estimation_speed/check_bits_search.jl` on 1 and on 4 threads,
  `check_bits_filter.jl`; 32,047 lines) give the same files, and the full test suite passes with the variable set (89
  test sets, the counts of the run without it). The lead's runs of 2026-12-26; the build script gave byte-identical
  libraries twice.
- 60,000 random BLAS and LAPACK jobs on 8 Julia threads matched the serial run (the agent's `stress.jl`).
- **Mac Pro (x86_64, Julia 1.13.2, OpenBLAS 0.3.30), 2026-12-27**: built with `OPENBLAS_TAG=v0.3.30` (31 minutes with 8
  make jobs; the patch applies unchanged). The three bits scripts give the files of Julia's library, except the sign bit
  of NaN log likelihoods (on x86_64 it depends on the compiler; the scripts now print every NaN as one value). On one
  task it is 2 to 5 % slower than Julia's library there; on 12 tasks the Hessian is 2.5 (SW2007) to 4.1 times (NKM with
  the PKF) faster than Julia's library at its best (`benchmark/RESULTS.md`, `macpro_*.csv` here). The full test suite
  passes with it under Julia 1.13 (Dynare.jl `beafd56`: 90 test sets, the same counts as with Julia's library).
- **Not checked**: Julia 1.10 (OpenBLAS 0.3.23: the patch applies to its source, nothing was built); Linux and Windows;
  complex routines. The tag must be that of the Julia in use (`OPENBLAS_TAG`). A whole library built this way with clang (its own C LAPACK) and Apple's Accelerate both change the
  last digits and fail parity tests: don't use them for that.

## What it gives (same machine; `time_newrat.jl 1,2,4 5` in a process with 4 Julia threads and the MCMC benchmark with 2 chains on 2 threads; medians of 3 interleaved rounds, load 2.1 to 3.1)

| Model | Measure | Tasks | Julia's library | With `DYNARE_BLAS` |
|---|---|---|---|---|
| NKM, PKF | Hessian (91 evaluations) | 1 / 2 / 4 | 0.092 / 0.055 / 0.057 s | 0.092 / 0.047 / 0.027 s |
| NKM, PKF | newrat, 5 iterations (1160 evaluations) | 1 / 2 / 4 | 1.132 / 1.023 / 0.963 s | 1.137 / 0.917 / 0.843 s |
| NKM, PKF | MCMC, 2 chains of 2000 draws | 2 | 2.94 s | 2.60 s |
| NKM, inversion filter | Hessian | 1 / 2 / 4 | 0.054 / 0.032 / 0.033 s | 0.053 / 0.029 / 0.022 s |
| NKM, inversion filter | newrat, 3 iterations (304 evaluations) | 1 / 2 / 4 | 0.162 / 0.129 / 0.133 s | 0.162 / 0.126 / 0.121 s |
| SW2007 | Hessian (1333 evaluations) | 1 / 2 / 4 | 1.182 / 0.711 / 0.761 s | 1.178 / 0.617 / 0.362 s |
| SW2007 | newrat, 3 iterations (894 evaluations) | 1 / 2 / 4 | 0.741 / 0.532 / 0.550 s | 0.740 / 0.489 / 0.432 s |

(`m4_newrat_<stock|patched>_round<k>.csv`, `m4_mcmc_2threads_<stock|patched>_round<k>.csv`.) With one task nothing
changes. The Hessian, whose evaluations are all independent, is about twice as fast on 4 tasks; newrat gains less
because its line searches are serial. The agent's wider measurement (chains on 4 tasks, one evaluation in each of 4
tasks) is in `benchmark/RESULTS.md`.

## Caveats
- It is tied to the OpenBLAS version of the Julia in use, and to LAPACK 3.12.0 for `dgges`: another Julia needs the
  build and the bits check again.
- The patch removes locks from a library that is not ours. The values it reads are written once, at initialisation,
  but strictly this is a read without synchronisation; it has not been proposed to OpenBLAS.
- 23 MB per platform, BSD-3 (OpenBLAS); LAPACK_jll 5.8 MB, BSD.
