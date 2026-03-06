#!/bin/bash

BUILD_TYPE="${1:-Debug}"

if [[ "$BUILD_TYPE" != "Debug" && "$BUILD_TYPE" != "Release" ]]; then
  echo "Usage: ./build.sh [Debug|Release]"
  exit 1
fi

BUILD_TESTS=$([[ "$BUILD_TYPE" == "Debug" ]] && echo ON || echo OFF)

module load gcc/12.3.0-iil3lno  mpich/4.1.1-xpoyz4t  cmake/3.26.3-xxgzxlv pumi catch2

mkdir -p build

cmake -S . -B build \
 --log-level=VERBOSE \
 -DCMAKE_BUILD_TYPE=${BUILD_TESTS} \
 -DBUILD_TESTING=ON \
 -DMFEM_ROOT=/users/bloomm2/externals/mfem/install \
 -DCMAKE_PREFIX_PATH="/users/bloomm2/externals/mp-units/2.5.0;/users/bloomm2/externals/" 
