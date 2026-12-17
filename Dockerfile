# Three stages in this file:
#   base:    AlmaLinux 8 with GCC 14 and CGAL 6.2.1, GMP, MPFR, Boost and TBB,
#            from the official sources
#   build:   compiles meshtools3d
#   (last):  small image with the program only
# AlmaLinux 8 (glibc 2.28): a program built there runs on the Linux systems of
# about 2018 and later. gcc-toolset-14 is the official newer compiler of
# AlmaLinux 8; CGAL 6.2 needs GCC 13.3 or later.
# The libraries are static, so that the program does not need them installed.
# TBB is a shared library: its developers do not support a static TBB. It is in
# the folder lib next to the program, where the program looks for it (rpath).

# ---------------------------------------------------------------- base
FROM almalinux:8 AS base

RUN dnf -y install dnf-plugins-core && \
    dnf config-manager --set-enabled powertools && \
    dnf -y install cmake gcc-toolset-14-gcc-c++ m4 make xz zlib-devel zlib-static && \
    dnf clean all

# compiler of gcc-toolset-14 for all the next steps
ENV PATH=/opt/rh/gcc-toolset-14/root/usr/bin:$PATH

# fetch <sha256> <file> <url>...: downloads from the first url that works,
# with retries (a server can be slow or down), and checks the checksum
RUN printf '%s\n' '#!/bin/sh' 'sum=$1; file=$2; shift 2' \
      'for url in "$@"; do' \
      '  if curl -sSfL --retry 3 --connect-timeout 30 -o "$file" "$url"; then' \
      '    echo "$sum  $file" | sha256sum -c - && exit 0' \
      '  fi' \
      '  echo "download failed: $url" >&2' \
      'done' 'exit 1' > /usr/local/bin/fetch && \
    chmod +x /usr/local/bin/fetch

# GMP and MPFR: AlmaLinux 8 has no static version
# installed in: /installs/gmp
RUN mkdir -p /tmp/gmp /installs/licenses && cd /tmp && \
    fetch a3c2b80201b89e68616f4ad30bc66aee4927c3ce50e33929ca819d5c43538898 gmp.tar.xz \
      https://ftp.gnu.org/gnu/gmp/gmp-6.3.0.tar.xz \
      https://ftpmirror.gnu.org/gnu/gmp/gmp-6.3.0.tar.xz \
      https://gmplib.org/download/gmp/gmp-6.3.0.tar.xz && \
    tar xJf gmp.tar.xz -C /tmp/gmp --strip-components=1 && \
    cp /tmp/gmp/COPYING.LESSERv3 /installs/licenses/GMP.txt && \
    cd /tmp/gmp && \
    ./configure --prefix=/installs/gmp --disable-shared --enable-static --with-pic > /dev/null && \
    make -j"$(nproc)" > /dev/null && make install > /dev/null && \
    rm -rf /tmp/gmp /tmp/gmp.tar.xz

RUN mkdir -p /tmp/mpfr && cd /tmp && \
    fetch b67ba0383ef7e8a8563734e2e889ef5ec3c3b898a01d00fa0a6869ad81c6ce01 mpfr.tar.xz \
      https://ftp.gnu.org/gnu/mpfr/mpfr-4.2.2.tar.xz \
      https://ftpmirror.gnu.org/gnu/mpfr/mpfr-4.2.2.tar.xz \
      https://www.mpfr.org/mpfr-4.2.2/mpfr-4.2.2.tar.xz && \
    tar xJf mpfr.tar.xz -C /tmp/mpfr --strip-components=1 && \
    cp /tmp/mpfr/COPYING.LESSER /installs/licenses/MPFR.txt && \
    cd /tmp/mpfr && \
    ./configure --prefix=/installs/gmp --with-gmp=/installs/gmp --disable-shared --enable-static --with-pic > /dev/null && \
    make -j"$(nproc)" > /dev/null && make install > /dev/null && \
    rm -rf /tmp/mpfr /tmp/mpfr.tar.xz

# Boost: only its headers are used
# installed in: /installs/boost
RUN mkdir -p /tmp/boost /installs/boost/include && cd /tmp && \
    fetch 5e93d582aff26868d581a52ae78c7d8edf3f3064742c6e77901a1f18a437eea9 boost.tar.gz \
      https://archives.boost.io/release/1.90.0/source/boost_1_90_0.tar.gz && \
    tar xzf boost.tar.gz -C /tmp/boost --strip-components=1 && \
    cp /tmp/boost/LICENSE_1_0.txt /installs/licenses/Boost.txt && \
    mv /tmp/boost/boost /installs/boost/include/ && \
    rm -rf /tmp/boost /tmp/boost.tar.gz

# TBB (oneTBB), shared
# installed in: /installs/tbb
RUN mkdir -p /tmp/tbb/build && cd /tmp && \
    fetch 01598a46c1162c27253a0de0236f520fd8ee8166e9ebb84a4243574f88e6e50a tbb.tar.gz \
      https://github.com/uxlfoundation/oneTBB/archive/refs/tags/v2022.3.0.tar.gz && \
    tar xzf tbb.tar.gz -C /tmp/tbb --strip-components=1 && \
    cp /tmp/tbb/LICENSE.txt /installs/licenses/TBB.txt && \
    cd /tmp/tbb/build && \
    cmake -DCMAKE_INSTALL_PREFIX=/installs/tbb -DCMAKE_INSTALL_LIBDIR=lib \
          -DCMAKE_BUILD_TYPE=Release -DTBB_TEST=OFF -DTBB_EXAMPLES=OFF \
          -DTBB_STRICT=OFF .. > /dev/null && \
    make -j"$(nproc)" > /dev/null && make install > /dev/null && \
    rm -rf /tmp/tbb /tmp/tbb.tar.gz

# CGAL: header-only, nothing to compile
# installed in: /installs/cgal
RUN mkdir -p /installs/cgal && cd /tmp && \
    fetch 8e7ce1e30e8ffcb3e69d153c3a561bb1f38bbb4becd8e6544cbaa0fb2889af62 cgal.tar.xz \
      https://github.com/CGAL/cgal/releases/download/v6.2.1/CGAL-6.2.1-library.tar.xz && \
    tar xJf cgal.tar.xz -C /installs/cgal --strip-components=1 && \
    cp /installs/cgal/LICENSE.GPL /installs/licenses/CGAL.txt && \
    sed -n '/Copyright/,/\*\//p' /usr/include/zlib.h > /installs/licenses/zlib.txt && \
    rm /tmp/cgal.tar.xz

# ---------------------------------------------------------------- build
FROM base AS build

COPY . /dependencies/meshtools3D_release

RUN mkdir -p /installs/meshtools3D_build && cd /installs/meshtools3D_build && \
    cmake -DCMAKE_BUILD_TYPE=Release \
          -DCGAL_DIR=/installs/cgal \
          -DBoost_INCLUDE_DIR=/installs/boost/include \
          -DTBB_DIR=/installs/tbb/lib/cmake/TBB \
          -DGMP_INCLUDE_DIR=/installs/gmp/include -DGMP_LIBRARIES=/installs/gmp/lib/libgmp.a \
          -DMPFR_INCLUDE_DIR=/installs/gmp/include -DMPFR_LIBRARIES=/installs/gmp/lib/libmpfr.a \
          -DZLIB_LIBRARY=/usr/lib64/libz.a \
          -DCMAKE_BUILD_WITH_INSTALL_RPATH=ON \
          -DCMAKE_INSTALL_RPATH='$ORIGIN/lib' \
          -DCMAKE_EXE_LINKER_FLAGS="-static-libgcc -static-libstdc++ -Wl,--as-needed" \
          /dependencies/meshtools3D_release && \
    make -j"$(nproc)" && \
    mkdir -p lib && cp -P /installs/tbb/lib/libtbb.so* /installs/tbb/lib/libtbbmalloc.so* lib/

# ---------------------------------------------------------------- program
FROM almalinux:8-minimal

LABEL Description="meshtools3d: meshes from segmented images"
LABEL org.opencontainers.image.source="https://github.com/cesare-corrado/meshtools3d"
LABEL org.opencontainers.image.licenses="GPL-3.0-or-later"

COPY --from=build /installs/meshtools3D_build/meshtools3d /installs/meshtools3D_build/meshtools3d
COPY --from=build /installs/meshtools3D_build/lib /installs/meshtools3D_build/lib
COPY --from=build /installs/licenses /installs/licenses
COPY LICENSE /installs/licenses/meshtools3d.txt
COPY ./dockerM3D.sh /installs/meshtools3D_build/dockerM3D.sh

RUN chmod +x /installs/meshtools3D_build/dockerM3D.sh

ENTRYPOINT ["/installs/meshtools3D_build/dockerM3D.sh"]

WORKDIR /data
