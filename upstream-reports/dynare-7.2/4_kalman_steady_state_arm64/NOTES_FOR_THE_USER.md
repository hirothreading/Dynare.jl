# Notes on report 4 (not for posting)

- Run here on the arm64 machine: the reproducer on stock 7.2, the same with the stand-in solver, `nm -m` on all mex files of the 7.2 and 7.1 arm64 packages, `otool -L`. For 7.1 only the symbols were looked at; its mex file was not called.
- **Not rerun by me:** the value on the x86_64 package (1.0504852540027596, measured by the project on macOS x86_64, MATLAB R2025b). In the report it is rounded to 15 digits.
- **There is no diff**, and no rebuilt mex file was tested: the fault is in the build. `kalman_steady_state.m` is only a stand-in that shows what a working solver gives; it is not meant as a fix.
- Possible cause, a guess, therefore not in the report: `meson.build` (tag 7.2, line 418) builds the file with `shared_module`, and as far as I know Meson allows undefined symbols in such modules on macOS. If the linker then ignored `libslicot64_pic.a` (for example because it was built for the other architecture; `macOS/deps/Makefile` keeps one folder per architecture), the result would look like this one. The build log would show it.
- In the 7.2 tag the package is built by `macOS/build.sh` for both architectures; in `master` the dependencies' Makefile is for arm64 only, so the build has changed since. A snapshot package may already be right. Testing one needs a download, which I did not do.
- I found no open issue about it (public issue search for `sb02od`, `slicot`, `kalman_steady_state`, 2026-12-25).
- `estimation/get_pstar.m` (lines 99-111) has the same `try`/`catch` as `dsge_likelihood.m`. Not run.
- The smoother without a fallback is a small matter of its own: where the Riccati equation has no solution, likelihood and smoother also differ. From reading only.
