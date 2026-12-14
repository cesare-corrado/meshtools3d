# Three stages in this file:
#   base:    Ubuntu 16.04 with CGAL 4.8.2, Boost and CMake, from the official sources
#   build:   compiles meshtools3d
#   (last):  small image with the program only
# Ubuntu 16.04: CGAL 4.8.2 needs an old compiler, and a program built there runs
# on newer Linux systems too.
# The libraries are static, so that the program does not need them installed;
# TBB has only a shared version: the program also looks for it in the folder lib
# next to itself (rpath), used by the archive of the GitHub releases.

# ---------------------------------------------------------------- base
FROM ubuntu:16.04 AS base

# OpenGL is only needed to build the ImageIO part of CGAL
RUN apt-get update && apt-get install -y --no-install-recommends \
        build-essential ca-certificates libgl1-mesa-dev libglu1-mesa-dev \
        libgmp-dev libmpfr-dev libtbb-dev wget xz-utils zlib1g-dev && \
    rm -rf /var/lib/apt/lists/*

# CMake installed in: /installs/cmake
RUN mkdir -p /installs/cmake && cd /tmp && \
    wget -q -O cmake.tar.gz https://cmake.org/files/v3.14/cmake-3.14.7-Linux-x86_64.tar.gz && \
    echo "85aa7e9d77a9848bfae26289424d4f1cb4a0b0579b0e30e31148a37f140c33c2  cmake.tar.gz" | sha256sum -c - && \
    tar xzf cmake.tar.gz -C /installs/cmake --strip-components=1 && \
    rm cmake.tar.gz

# Boost installed in: /installs/boost
RUN mkdir -p /tmp/boost && cd /tmp && \
    wget -q -O boost.tar.gz https://archives.boost.io/release/1.65.0/source/boost_1_65_0.tar.gz && \
    echo "8a142d33ab4b4ed0de3abea3280ae3b2ce91c48c09478518c73e5dd2ba8f20aa  boost.tar.gz" | sha256sum -c - && \
    tar xzf boost.tar.gz -C /tmp/boost --strip-components=1 && \
    mkdir -p /installs/licenses && cp /tmp/boost/LICENSE_1_0.txt /installs/licenses/Boost.txt && \
    cd /tmp/boost && \
    ./bootstrap.sh --prefix=/installs/boost --with-libraries=system,thread,filesystem && \
    ./b2 -j"$(nproc)" link=static variant=release threading=multi install > /tmp/boost.log && \
    rm -rf /tmp/boost /tmp/boost.tar.gz /tmp/boost.log

# CGAL installed in: /installs/cgal
# sed: removes the OpenGL calls of two drawing functions that meshtools3d does not
# use; otherwise the program would need OpenGL to start
RUN mkdir -p /tmp/cgal/build && cd /tmp && \
    wget -q -O cgal.tar.xz "https://github.com/CGAL/cgal/releases/download/releases%2FCGAL-4.8.2/CGAL-4.8.2.tar.xz" && \
    echo "eb459d3780c04600fe7c2a8721d55f9bab914322b332c824de0ffeeb90bb8b54  cgal.tar.xz" | sha256sum -c - && \
    tar xJf cgal.tar.xz -C /tmp/cgal --strip-components=1 && \
    sed -i -E 's/^ *gl(PointSize|LineWidth|Color3ub|Begin|Vertex3d|End)\(.*\);$//' \
          /tmp/cgal/include/CGAL/Image_3_impl.h && \
    cp /tmp/cgal/LICENSE /installs/licenses/CGAL.txt && \
    for p in libtbb2 libgmp10 libmpfr4 zlib1g; do \
        cp /usr/share/doc/$p/copyright /installs/licenses/$p.txt; done && \
    cd /tmp/cgal/build && \
    /installs/cmake/bin/cmake \
          -DCMAKE_INSTALL_PREFIX=/installs/cgal \
          -DCMAKE_BUILD_TYPE=Release \
          -DBUILD_SHARED_LIBS=OFF \
          -DBOOST_ROOT=/installs/boost \
          -DBoost_USE_STATIC_LIBS=ON \
          -DGMP_LIBRARIES=/usr/lib/x86_64-linux-gnu/libgmp.a \
          -DMPFR_LIBRARIES=/usr/lib/x86_64-linux-gnu/libmpfr.a \
          -DZLIB_LIBRARY_RELEASE=/usr/lib/x86_64-linux-gnu/libz.a \
          -DWITH_CGAL_Qt5=OFF \
          .. && \
    make -j"$(nproc)" && make install && \
    test -f /installs/cgal/lib/libCGAL_ImageIO.a && \
    rm -rf /tmp/cgal /tmp/cgal.tar.xz

# ---------------------------------------------------------------- build
FROM base AS build

COPY . /dependencies/meshtools3D_release

RUN mkdir -p /installs/meshtools3D_build && cd /installs/meshtools3D_build && \
    /installs/cmake/bin/cmake \
          -DCMAKE_BUILD_TYPE=Release \
          -DCGAL_DIR=/installs/cgal/lib/CGAL \
          -DBOOST_ROOT=/installs/boost \
          -DBoost_USE_STATIC_LIBS=ON \
          -DCMAKE_BUILD_WITH_INSTALL_RPATH=ON \
          -DCMAKE_INSTALL_RPATH='$ORIGIN/lib' \
          -DCMAKE_EXE_LINKER_FLAGS="-static-libgcc -static-libstdc++ -Wl,--as-needed" \
          /dependencies/meshtools3D_release && \
    make -j"$(nproc)"

# ---------------------------------------------------------------- program
FROM ubuntu:16.04

LABEL Description="meshtools3d: meshes from segmented images"
LABEL org.opencontainers.image.source="https://github.com/cesare-corrado/meshtools3d"
LABEL org.opencontainers.image.licenses="GPL-3.0-or-later"

RUN apt-get update && apt-get install -y --no-install-recommends libtbb2 && \
    rm -rf /var/lib/apt/lists/*

COPY --from=build /installs/meshtools3D_build/meshtools3d /installs/meshtools3D_build/meshtools3d
COPY --from=build /installs/licenses /installs/licenses
COPY LICENSE /installs/licenses/meshtools3d.txt
COPY ./dockerM3D.sh /installs/meshtools3D_build/dockerM3D.sh

RUN chmod +x /installs/meshtools3D_build/dockerM3D.sh

ENTRYPOINT ["/installs/meshtools3D_build/dockerM3D.sh"]

WORKDIR /data
