# A Dynare 7.2 build of the preprocessor (local, opt-in)

`DynarePreprocessor_jll` is pinned at `~7.0.0`, a build that predates Dynare 7.0, and no 7.2 build is registered.
This folder builds the preprocessor of Dynare 7.2 from source, with the Julia-only changes that the pinned build
carries, so that one binary accepts both the options of Dynare 7.2 and the syntax that Dynare.jl's own models use.
Nothing here changes the default: Dynare.jl uses the binary only when `DYNARE_PREPROCESSOR` names it
(`src/DynarePreprocessor.jl`).

## Source

- Repository: `https://git.dynare.org/Dynare/preprocessor` (GPL-3 or later, Dynare Team).
- Commit `991946e9a43b5e0a8737c34d0f03a05a52fcd33e`: the `preprocessor` submodule of Dynare's tag `7.2`.
- `patches/`: the commits of the tag `julia-7.0.0` (the pinned build) that are not in Dynare 7.2, replayed on that
  commit. The author of each is in its header.

| Patch | Commit of `julia-7.0.0` | What it does | Replayed |
|---|---|---|---|
| 0001 | `74b55841` | build system: the threads dependency | as it is |
| 0002 | `7d3a9984` | option `nonstationary` of `stoch_simul` | one conflicting line: 7.2's token list, with `ENDVAL_STEADY_NOCHECK`, kept |
| 0003 | `1f183ba1` | undefined symbols allowed in `steady_state_model` | as it is |
| 0004 | `e2025a38` | no warning for variables that `steady_state_model` leaves out | one conflicting line: 7.2's `'\n'` for `endl` kept |
| 0005 | `e4ba4611` | an `initval` block may follow an `endval` block | as it is |

Left out: `801575c5` ("remove param derivatives rpp gpp hp g3p"). It changes the parameter-derivative files written
for Julia, whose format Dynare 7.2 changed; Dynare.jl reads none of them.

## Build

```
preprocessor/build_preprocessor72.sh            # writes preprocessor/build/dynare-preprocessor (ignored by git)
export DYNARE_PREPROCESSOR=$PWD/preprocessor/build/dynare-preprocessor
```

It needs Homebrew's `meson`, `ninja`, `bison` (macOS ships 2.3; 3.2 or later is needed) and `boost` (headers only),
with the `flex` and `clang` of the command line tools.

Built and compared on the M4 Mac mini (Apple clang 17, macOS 27 SDK: 20 seconds) and on the 2013 Mac Pro (Apple clang
17, macOS 15.5 SDK, whose libc++ has `std::jthread` only with `-fexperimental-library`, which the script adds when
needed: one minute). On the Mac Pro Homebrew has no bottles for Intel any more and compiles Boost from source
(about an hour).
