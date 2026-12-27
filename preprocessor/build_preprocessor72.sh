#!/bin/bash
# Builds the preprocessor of Dynare 7.2 with the Julia-only changes of the pinned DynarePreprocessor_jll (patches/), on macOS.
#   preprocessor/build_preprocessor72.sh [build folder, default preprocessor/build (ignored by git)] [jobs, default 4]
# The source is commit 991946e9 of https://git.dynare.org/Dynare/preprocessor, the submodule of Dynare's tag 7.2; it is
# cloned into <build folder>/src. Needs Homebrew's meson, ninja, bison (>= 3.2; macOS has 2.3) and boost (headers only),
# and the flex and clang of the command line tools. Nothing is installed: the binary is <build folder>/dynare-preprocessor.
# Use it in Dynare.jl with the environment variable DYNARE_PREPROCESSOR=<build folder>/dynare-preprocessor.
set -euo pipefail
HERE=$(cd "$(dirname "$0")" && pwd); mkdir -p "${1:-$HERE/build}"; BUILD=$(cd "${1:-$HERE/build}" && pwd); JOBS=${2:-4}
COMMIT=991946e9a43b5e0a8737c34d0f03a05a52fcd33e
BREW=$(command -v brew || true)       # not on the PATH of a non-interactive ssh shell
for b in /opt/homebrew/bin/brew /usr/local/bin/brew; do [ -z "$BREW" ] && [ -x "$b" ] && BREW=$b; done
[ -n "$BREW" ] || { echo "Homebrew not found"; exit 1; }
PREFIX=$("$BREW" --prefix)
export PATH="$PREFIX/opt/bison/bin:$PREFIX/bin:$PATH" BOOST_ROOT="$PREFIX/opt/boost"
cd "$BUILD"
[ -d src/.git ] || git clone -q https://git.dynare.org/Dynare/preprocessor.git src
cd src
git checkout -q -f "$COMMIT"
for p in "$HERE"/patches/*.patch; do git apply "$p"; done
rm -rf "$BUILD/obj"
# std::jthread: the libc++ of older macOS SDKs (15.5 on the Mac Pro) has it only with -fexperimental-library
if [ -z "${CXXFLAGS_EXTRA:-}" ] && ! printf '#include <thread>\nstd::jthread t;\n' | c++ -std=c++20 -fsyntax-only -x c++ - 2>/dev/null; then
  CXXFLAGS_EXTRA=-fexperimental-library
fi
meson setup "$BUILD/obj" --buildtype=release ${CXXFLAGS_EXTRA:+-Dcpp_args="$CXXFLAGS_EXTRA"} ${CXXFLAGS_EXTRA:+-Dcpp_link_args="$CXXFLAGS_EXTRA"} > "$BUILD/setup.log" 2>&1 || { tail -30 "$BUILD/setup.log"; exit 1; }
meson compile -C "$BUILD/obj" -j "$JOBS" > "$BUILD/compile.log" 2>&1 || { grep -m5 -B2 -A12 "error:" "$BUILD/compile.log"; exit 1; }
cp "$BUILD/obj/src/dynare-preprocessor" "$BUILD/dynare-preprocessor"
ls -l "$BUILD/dynare-preprocessor"; otool -L "$BUILD/dynare-preprocessor" | tail -n +2
