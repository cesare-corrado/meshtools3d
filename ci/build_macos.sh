#!/bin/bash
# Builds meshtools3d on macOS and makes the archive for the GitHub releases.
# usage: ci/build_macos.sh <work folder> <output folder>
# The program runs on macOS 10.13 or newer on Intel (11.0 on Apple Silicon,
# the oldest there). GMP and MPFR are built here and linked statically; CGAL
# and Boost are headers only. No TBB: meshing is sequential.
set -eu
root=$(cd "$(dirname "$0")/.." && pwd)
mkdir -p "$1" "$2"
work=$(cd "$1" && pwd)
out=$(cd "$2" && pwd)
arch=$(uname -m)
if [ "$arch" = x86_64 ]; then
  export MACOSX_DEPLOYMENT_TARGET=10.13
else
  export MACOSX_DEPLOYMENT_TARGET=11.0
fi
deps=$work/deps
licenses=$work/licenses
mkdir -p "$deps" "$licenses"
jobs=$(sysctl -n hw.ncpu)

get() {  # sha256, file, url [more urls (mirrors)]
  sum=$1 file=$2; shift 2
  for url in "$@"; do
    if curl -sSfL --retry 3 --connect-timeout 30 -o "$work/$file" "$url"; then
      echo "$sum  $work/$file" | shasum -a 256 -c - && return 0
    fi
    echo "download failed: $url" >&2
  done
  return 1
}

get a3c2b80201b89e68616f4ad30bc66aee4927c3ce50e33929ca819d5c43538898 gmp.tar.xz \
    https://ftp.gnu.org/gnu/gmp/gmp-6.3.0.tar.xz https://ftpmirror.gnu.org/gnu/gmp/gmp-6.3.0.tar.xz \
    https://gmplib.org/download/gmp/gmp-6.3.0.tar.xz
get b67ba0383ef7e8a8563734e2e889ef5ec3c3b898a01d00fa0a6869ad81c6ce01 mpfr.tar.xz \
    https://ftp.gnu.org/gnu/mpfr/mpfr-4.2.2.tar.xz https://ftpmirror.gnu.org/gnu/mpfr/mpfr-4.2.2.tar.xz \
    https://www.mpfr.org/mpfr-4.2.2/mpfr-4.2.2.tar.xz
get 5e93d582aff26868d581a52ae78c7d8edf3f3064742c6e77901a1f18a437eea9 boost.tar.gz \
    https://archives.boost.io/release/1.90.0/source/boost_1_90_0.tar.gz
get 8e7ce1e30e8ffcb3e69d153c3a561bb1f38bbb4becd8e6544cbaa0fb2889af62 cgal.tar.xz \
    https://github.com/CGAL/cgal/releases/download/v6.2.1/CGAL-6.2.1-library.tar.xz

cd "$work"
mkdir -p gmp && tar xJf gmp.tar.xz -C gmp --strip-components=1
(cd gmp && ./configure --prefix="$deps" --disable-shared --enable-static --with-pic > /dev/null && make -j"$jobs" > /dev/null && make install > /dev/null)
cp gmp/COPYING.LESSERv3 "$licenses/GMP.txt"
mkdir -p mpfr && tar xJf mpfr.tar.xz -C mpfr --strip-components=1
(cd mpfr && ./configure --prefix="$deps" --with-gmp="$deps" --disable-shared --enable-static --with-pic > /dev/null && make -j"$jobs" > /dev/null && make install > /dev/null)
cp mpfr/COPYING.LESSER "$licenses/MPFR.txt"
mkdir -p boost && tar xzf boost.tar.gz -C boost --strip-components=1
cp boost/LICENSE_1_0.txt "$licenses/Boost.txt"
mkdir -p cgal && tar xJf cgal.tar.xz -C cgal --strip-components=1
cp cgal/LICENSE.GPL "$licenses/CGAL.txt"

# CMake 3.30 and later (the runners have CMake 4) find Boost only through its
# BoostConfig.cmake file, which the source archive does not have. CGAL uses only
# the Boost headers, so a minimal config file is enough.
mkdir -p "$work/boost-cmake"
cat > "$work/boost-cmake/BoostConfig.cmake" <<EOF
set(Boost_FOUND TRUE)
set(Boost_VERSION 1.90.0)
set(Boost_INCLUDE_DIRS "$work/boost")
set(Boost_LIBRARIES "")
if(NOT TARGET Boost::headers)
  add_library(Boost::headers INTERFACE IMPORTED)
  set_target_properties(Boost::headers PROPERTIES INTERFACE_INCLUDE_DIRECTORIES "$work/boost")
  add_library(Boost::boost ALIAS Boost::headers)
endif()
EOF
cat > "$work/boost-cmake/BoostConfigVersion.cmake" <<'EOF'
set(PACKAGE_VERSION 1.90.0)
if(PACKAGE_FIND_VERSION VERSION_GREATER PACKAGE_VERSION)
  set(PACKAGE_VERSION_COMPATIBLE FALSE)
else()
  set(PACKAGE_VERSION_COMPATIBLE TRUE)
endif()
EOF

mkdir -p build && cd build
cmake -DCMAKE_BUILD_TYPE=Release \
      -DCMAKE_DISABLE_FIND_PACKAGE_TBB=ON -DCMAKE_DISABLE_FIND_PACKAGE_GMPXX=ON \
      -DCGAL_DIR="$work/cgal" \
      -DBoost_INCLUDE_DIR="$work/boost" -DBoost_DIR="$work/boost-cmake" \
      -DGMP_INCLUDE_DIR="$deps/include" -DGMP_LIBRARIES="$deps/lib/libgmp.a" \
      -DMPFR_INCLUDE_DIR="$deps/include" -DMPFR_LIBRARIES="$deps/lib/libmpfr.a" \
      "$root" > cmake.log || { cat cmake.log; exit 1; }
make -j"$jobs"
echo "Linked libraries:"
otool -L meshtools3d
# Only system libraries: a library of Homebrew (on the runner) is not on the users' Macs.
if otool -L meshtools3d | tail -n +2 | grep -vE "^[[:space:]]*(/usr/lib/|/System/)"; then
  echo "error: the program links libraries that are not part of macOS" >&2
  exit 1
fi
echo "Minimum macOS:"
otool -l meshtools3d | grep -A4 -E "LC_BUILD_VERSION|LC_VERSION_MIN_MACOSX" | grep -E "minos|version"

name=meshtools3d-$(cat "$root/VERSION")-macos-$arch
rm -rf "${out:?}/$name"
mkdir -p "$out/$name"
cp meshtools3d "$out/$name/"
cp -R "$licenses" "$out/$name/licenses"
cp "$root/LICENSE" "$root/README.md" "$root/data-template" "$out/$name/"
tar czf "$out/$name.tar.gz" -C "$out" "$name"
(cd "$out" && shasum -a 256 "$name.tar.gz" > "$name.tar.gz.sha256")
echo "$out/$name/meshtools3d"
