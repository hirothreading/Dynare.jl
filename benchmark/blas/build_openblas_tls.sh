#!/bin/bash
# Builds OpenBLAS (0.3.29, or the tag in OPENBLAS_TAG) with clang and make only (macOS, arm64 or x86_64; no Fortran compiler, no objconv), in four
# versions that differ in one object file, the buffer allocator (driver/others/memory.c):
#   libopenblas64_ctl.dylib    the allocator of the library Julia ships (one mutex): the control for the compiler and C LAPACK
#   libopenblas64_tls.dylib    USE_TLS=1, OpenBLAS's source unchanged
#   libopenblas64_tlsnl.dylib  USE_TLS=1, and the locks that its allocator still takes at every call left out
#   libopenblas64_blas.dylib   the same without the routines of the reference LAPACK, to be forwarded over Julia's library
#                              (clear = false): BLAS and OpenBLAS's own getrf, getrs, potrf, trtri, ... from here, gges etc. from Julia's
# ILP64, symbols with the suffix 64_, DYNAMIC_ARCH, NO_AFFINITY, NUM_THREADS=512, as openblas_get_config64_ of Julia's library reports.
# -ffp-contract=off: the C kernels of Julia's library (trsm on arm64) don't use fused multiply-add; with clang's default they
# do, and every solve gets other last bits. The reference LAPACK, which gfortran compiles with them there, keeps clang's default.
#   ./build_openblas_tls.sh <OpenBLAS source folder, tag v0.3.29> <output folder> [make jobs, default 4]
# The source: git clone --depth 1 --branch v0.3.29 https://github.com/OpenMathLib/OpenBLAS <folder>
# openblas_tls_nolock.patch must be beside this script. Nothing is installed; everything is written in the two folders. Load a library in Julia with
#   using LinearAlgebra; BLAS.lbt_forward("<output>/libopenblas64_tlsnl.dylib"; clear = true)
set -euo pipefail
HERE=$(cd "$(dirname "$0")" && pwd); SRC=$(cd "$1" && pwd); mkdir -p "$2"; OUT=$(cd "$2" && pwd); JOBS=${3:-4}
export MACOSX_DEPLOYMENT_TARGET=11.0
case $(uname -m) in
  arm64)  TARGET=ARMV8 ;;       # Julia's build, from openblas.pc of OpenBLAS32_jll 0.3.29
  x86_64) TARGET=PRESCOTT ;;    # the oldest core of DYNAMIC_ARCH; the kernels are chosen at run time
esac
FLAGS=(CC=/usr/bin/clang HOSTCC=/usr/bin/clang NOFORTRAN=1 C_LAPACK=1 TARGET=$TARGET DYNAMIC_ARCH=1 INTERFACE64=1 BINARY=64
       USE_THREAD=1 NO_AFFINITY=1 NUM_THREADS=512 NO_SHARED=1 NO_TEST=1 MAKE_NB_JOBS=$JOBS)
cd "$SRC"
TAG=${OPENBLAS_TAG:-v0.3.29}   # the version of the OpenBLAS that the Julia in use ships (BLAS.get_config()): 0.3.29 with Julia 1.12, 0.3.30 with 1.13, 0.3.23 with 1.10
[ "$(git describe --tags 2>/dev/null || echo "$TAG")" = "$TAG" ] || { echo "not $TAG"; exit 1; }
git checkout -q driver/others/memory.c 2>/dev/null || true
if [ -z "${RELINK:-}" ]; then       # RELINK=1: keep the objects of an earlier run and only make the libraries again
make "${FLAGS[@]}" clean > /dev/null 2>&1     # a second make in a built tree fails
make -j"$JOBS" "${FLAGS[@]}" COMMON_OPT="-O2 -ffp-contract=off" libs > "$OUT/make.log" 2>&1
make -j"$JOBS" "${FLAGS[@]}" netlib >> "$OUT/make.log" 2>&1
make -C exports "${FLAGS[@]}" osx.def >> "$OUT/make.log" 2>&1
fi
LIB=$(ls -t libopenblas*.a | grep -v renamed | head -1); LIB=$(readlink "$LIB" || echo "$LIB")
echo "archive: $LIB"

# the compile command of memory.o, taken from make's own output
grep -h -E "clang .* memory\.c -o memory\." "$OUT/make.log" | head -1 | sed 's#^.*/usr/bin/clang#/usr/bin/clang#' > "$OUT/memory_cmd.txt" || true
[ -s "$OUT/memory_cmd.txt" ] || { echo "no compile command for memory.o"; exit 1; }
cp driver/others/memory.c "$OUT/memory_stock.c"
# the version without the locks of the TLS allocator
cp "$OUT/memory_stock.c" "$OUT/memory_nolock.c"; patch -s "$OUT/memory_nolock.c" "$HERE/openblas_tls_nolock.patch"

nm -gU "$LIB" 2>/dev/null | awk '{print $NF}' | sort -u > "$OUT/defined.txt"
sort -u exports/osx.def | comm -12 - "$OUT/defined.txt" > "$OUT/exported.txt"
# the routines of the reference LAPACK
find lapack-netlib -name '*.o' -print0 | xargs -0 nm -gU 2>/dev/null | awk 'NF==3 {print $3}' | sort -u > "$OUT/netlib.txt"
for v in ctl tls tlsnl blas; do
  case $v in ctl) S=memory_stock.c; D=;; tls) S=memory_stock.c; D=-DUSE_TLS;; tlsnl|blas) S=memory_nolock.c; D=-DUSE_TLS;; esac
  E=$OUT/exported.txt; [ $v = blas ] && { comm -23 "$OUT/exported.txt" "$OUT/netlib.txt" > "$OUT/exported_blas.txt"; E=$OUT/exported_blas.txt; }
  awk '{print $1, $1 "64_"}' "$E" > "$OUT/aliases.txt"; awk '{print $1 "64_"}' "$E" > "$OUT/exported64.txt"
  cp "$LIB" "$OUT/$v.a"
  cp "$OUT/$S" driver/others/memory_variant.c
  CMD=$(sed -e "s#memory\.c#memory_variant.c#" -e "s#-o [^ ]*#-o $OUT/memory.o#" "$OUT/memory_cmd.txt")
  (cd driver/others; eval "$CMD $D")
  rm driver/others/memory_variant.c
  M=$(ar t "$OUT/$v.a" | grep -E '^memory\.' ); [ "$(echo "$M" | wc -l)" -eq 1 ]
  mv "$OUT/memory.o" "$OUT/$M"; ar d "$OUT/$v.a" "$M"; ar q "$OUT/$v.a" "$OUT/$M" 2>/dev/null; ranlib "$OUT/$v.a" 2>/dev/null
  /usr/bin/clang -dynamiclib -Wl,-all_load "$OUT/$v.a" -Wl,-alias_list,"$OUT/aliases.txt" -Wl,-exported_symbols_list,"$OUT/exported64.txt" \
    -install_name "@rpath/libopenblas64_$v.dylib" -o "$OUT/libopenblas64_$v.dylib" 2> "$OUT/link_$v.log" || { cat "$OUT/link_$v.log"; exit 1; }
  rm "$OUT/$v.a" "$OUT/$M"
  ls -l "$OUT/libopenblas64_$v.dylib"
done
