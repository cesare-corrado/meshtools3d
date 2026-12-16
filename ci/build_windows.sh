#!/bin/bash
# Builds meshtools3d on Windows (Git Bash, MSVC) and makes the archive for the
# GitHub releases.
# usage: ci/build_windows.sh <work folder> <output folder>
# GMP, MPFR and zlib come from vcpkg (x64-windows-static-release, in
# ci/vcpkg-triplets) and are linked
# statically, with the static C++ runtime: one .exe, no DLLs to ship. CGAL and
# Boost are headers only, from the same archives as on Linux and macOS.
# No TBB: meshing is sequential.
set -eu
root=$(cd "$(dirname "$0")/.." && pwd)
mkdir -p "$1" "$2"
work=$(cd "$1" && pwd)
out=$(cd "$2" && pwd)
licenses=$work/licenses
mkdir -p "$licenses"

get() {  # sha256, file, url [more urls (mirrors)]
  sum=$1 file=$2; shift 2
  for url in "$@"; do
    if curl -sSfL --retry 3 --connect-timeout 30 -o "$work/$file" "$url"; then
      echo "$sum  $work/$file" | sha256sum -c - && return 0
    fi
    echo "download failed: $url" >&2
  done
  return 1
}

get 5e93d582aff26868d581a52ae78c7d8edf3f3064742c6e77901a1f18a437eea9 boost.tar.gz \
    https://archives.boost.io/release/1.90.0/source/boost_1_90_0.tar.gz
get 8e7ce1e30e8ffcb3e69d153c3a561bb1f38bbb4becd8e6544cbaa0fb2889af62 cgal.tar.xz \
    https://github.com/CGAL/cgal/releases/download/v6.2.1/CGAL-6.2.1-library.tar.xz

# GMP, MPFR and zlib: installed by vcpkg before this script, from PowerShell
# (vcpkg's own MSYS2 can hang when it is started from Git Bash). See build.yml.
deps=$(cygpath -u "${M3D_VCPKG_DEPS:?set M3D_VCPKG_DEPS to the vcpkg installed folder}")
for p in gmp mpfr zlib; do cp "$deps/share/$p/copyright" "$licenses/$p.txt"; done

cd "$work"
# Boost has many small files: extract only what is needed (the headers)
mkdir -p boost && tar xzf boost.tar.gz -C boost --strip-components=1 \
    boost_1_90_0/boost boost_1_90_0/LICENSE_1_0.txt
cp boost/LICENSE_1_0.txt "$licenses/Boost.txt"
mkdir -p cgal && tar xJf cgal.tar.xz -C cgal --strip-components=1
cp cgal/LICENSE.GPL "$licenses/CGAL.txt"

# CMake 3.30 and later find Boost only through its BoostConfig.cmake file,
# which the source archive does not have. CGAL uses only the Boost headers.
w=$(cygpath -m "$work")
mkdir -p boost-cmake
cat > boost-cmake/BoostConfig.cmake <<EOC
set(Boost_FOUND TRUE)
set(Boost_VERSION 1.90.0)
set(Boost_INCLUDE_DIRS "$w/boost")
set(Boost_LIBRARIES "")
if(NOT TARGET Boost::headers)
  add_library(Boost::headers INTERFACE IMPORTED)
  set_target_properties(Boost::headers PROPERTIES INTERFACE_INCLUDE_DIRECTORIES "$w/boost")
  add_library(Boost::boost ALIAS Boost::headers)
endif()
EOC
cat > boost-cmake/BoostConfigVersion.cmake <<'EOC'
set(PACKAGE_VERSION 1.90.0)
if(PACKAGE_FIND_VERSION VERSION_GREATER PACKAGE_VERSION)
  set(PACKAGE_VERSION_COMPATIBLE FALSE)
else()
  set(PACKAGE_VERSION_COMPATIBLE TRUE)
endif()
EOC

d=$(cygpath -m "$deps")
mkdir -p build && cd build
cmake -A x64 \
      -DCMAKE_MSVC_RUNTIME_LIBRARY=MultiThreaded \
      -DCMAKE_DISABLE_FIND_PACKAGE_TBB=ON -DCMAKE_DISABLE_FIND_PACKAGE_GMPXX=ON \
      -DCGAL_DIR="$w/cgal" \
      -DBoost_INCLUDE_DIR="$w/boost" -DBoost_DIR="$w/boost-cmake" \
      -DGMP_INCLUDE_DIR="$d/include" -DGMP_LIBRARIES="$d/lib/gmp.lib" \
      -DMPFR_INCLUDE_DIR="$d/include" -DMPFR_LIBRARIES="$d/lib/mpfr.lib" \
      -DZLIB_ROOT="$d" \
      "$(cygpath -m "$root")" > cmake.log || { cat cmake.log; exit 1; }
cmake --build . --config Release --parallel
exe=Release/meshtools3d.exe
echo "Linked libraries:"
ldd "$exe"
# Only libraries of Windows: no DLL is shipped with the program.
if ldd "$exe" | grep -viE "=> /c/windows/"; then
  echo "error: the program needs DLLs that are not part of Windows" >&2
  exit 1
fi

name=meshtools3d-$(cat "$root/VERSION")-windows-x86_64
rm -rf "${out:?}/$name"
mkdir -p "$out/$name"
cp "$exe" "$out/$name/"
cp -R "$licenses" "$out/$name/licenses"
cp "$root/LICENSE" "$root/README.md" "$root/data-template" "$out/$name/"
(cd "$out" && 7z a -tzip -bd "$name.zip" "$name" > /dev/null && sha256sum "$name.zip" > "$name.zip.sha256")
echo "$out/$name/meshtools3d.exe"
