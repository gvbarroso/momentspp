
# syntax=docker/dockerfile:1

# ============================================================
# STAGE 1: BUILD
# ============================================================

FROM debian:bookworm-slim AS build

ARG DEBIAN_FRONTEND=noninteractive

# Build configuration
ARG NCORES=1
ARG EIGEN_VERSION=3.4

# Pinned Bio++ dependencies
ARG BPP_CORE_VERSION=9f8d3e2300afb1d4a9e06c0a99ac3c7aeba03581
ARG BPP_SEQ_VERSION=fe03cf8c41508bf31199e052116e31d2e4beca02
ARG BPP_PHYL_VERSION=1b16ca9028f7a06fb15fc64ae82d5c57d970be64

ARG YAML_CPP_VERSION=0.8.0

# Common CMake configuration
ARG BPP_MPP_CMAKE_ARGS="-DCMAKE_INSTALL_PREFIX=/usr/local -DCMAKE_PREFIX_PATH=/usr/local -DCMAKE_INSTALL_RPATH=/usr/local/lib -DCMAKE_INSTALL_RPATH_USE_LINK_PATH=ON"

# ------------------------------------------------------------
# Install build tools and ALL required development libraries
# ------------------------------------------------------------

RUN set -eux; \
    apt-get update; \
    apt-get install -y --no-install-recommends \
        build-essential \
        cmake \
        git \
        ca-certificates \
        pkg-config \
        libboost-iostreams-dev \
        libgsl-dev \
        libmpfr-dev \
        libgmp-dev; \
    rm -rf /var/lib/apt/lists/*

# Allow build tools to find locally installed libraries
ENV LD_LIBRARY_PATH=/usr/local/lib

WORKDIR /tmp/dependencies

# ============================================================
# 1. EIGEN
# ============================================================

RUN set -eux; \
    git clone https://gitlab.com/libeigen/eigen.git; \
    git -C eigen checkout "${EIGEN_VERSION}"; \
    cmake -S eigen -B eigen/build \
        -DCMAKE_INSTALL_PREFIX=/usr/local; \
    cmake --build eigen/build --parallel "${NCORES}"; \
    cmake --install eigen/build; \
    rm -rf eigen

# ============================================================
# 2. BIO++ CORE
# ============================================================

RUN set -eux; \
    git clone https://github.com/BioPP/bpp-core.git; \
    git -C bpp-core checkout "${BPP_CORE_VERSION}"; \
    cmake -S bpp-core -B bpp-core/build ${BPP_MPP_CMAKE_ARGS}; \
    cmake --build bpp-core/build --parallel "${NCORES}"; \
    cmake --install bpp-core/build; \
    rm -rf bpp-core

# ============================================================
# 3. BIO++ SEQUENCE
# ============================================================

RUN set -eux; \
    git clone https://github.com/BioPP/bpp-seq.git; \
    git -C bpp-seq checkout "${BPP_SEQ_VERSION}"; \
    cmake -S bpp-seq -B bpp-seq/build ${BPP_MPP_CMAKE_ARGS}; \
    cmake --build bpp-seq/build --parallel "${NCORES}"; \
    cmake --install bpp-seq/build; \
    rm -rf bpp-seq

# ============================================================
# 4. BIO++ PHYLOGENETICS
# ============================================================

RUN set -eux; \
    git clone https://github.com/BioPP/bpp-phyl.git; \
    git -C bpp-phyl checkout "${BPP_PHYL_VERSION}"; \
    cmake -S bpp-phyl -B bpp-phyl/build ${BPP_MPP_CMAKE_ARGS}; \
    cmake --build bpp-phyl/build --parallel "${NCORES}"; \
    cmake --install bpp-phyl/build; \
    rm -rf bpp-phyl

# ============================================================
# 5. YAML-CPP
# ============================================================

RUN set -eux; \
    git clone https://github.com/jbeder/yaml-cpp.git; \
    git -C yaml-cpp checkout "${YAML_CPP_VERSION}"; \
    cmake -S yaml-cpp -B yaml-cpp/build \
        -DCMAKE_INSTALL_PREFIX=/usr/local \
        -DCMAKE_PREFIX_PATH=/usr/local; \
    cmake --build yaml-cpp/build --parallel "${NCORES}"; \
    cmake --install yaml-cpp/build; \
    rm -rf yaml-cpp

# ============================================================
# 6. BUILD MOMENTSPP
# ============================================================

WORKDIR /opt/momentspp

COPY src/ src/
COPY CMakeLists.txt .

RUN set -eux; \
    cmake -S . -B build ${BPP_MPP_CMAKE_ARGS}; \
    cmake --build build --parallel "${NCORES}"; \
    cmake --install build; \
    find /usr/local/lib -type f -name '*.a' -delete; \
    ldconfig

# ============================================================
# STAGE 2: RUNTIME
# ============================================================

FROM debian:bookworm-slim AS final

ARG DEBIAN_FRONTEND=noninteractive

# Install runtime dependencies, including MPFR and GMP
RUN set -eux; \
    apt-get update; \
    apt-get install -y --no-install-recommends \
        libboost-iostreams1.74.0 \
        libgomp1 \
        libgsl27 \
        libmpfr6 \
        libgmp10; \
    rm -rf /var/lib/apt/lists/*

# Copy compiled libraries and executables
COPY --from=build /usr/local/lib/ /usr/local/lib/
COPY --from=build /usr/local/bin/ /usr/local/bin/

# Register shared libraries
RUN ldconfig

# Default executable
ENTRYPOINT ["momentspp"]

