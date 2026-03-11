#!/bin/bash

BUILD_TYPE="${1:-Debug}"

if [[ "$BUILD_TYPE" != "Debug" && "$BUILD_TYPE" != "Release" ]]; then
  echo "Usage: ./build.sh [Debug|Release]"
  exit 1
fi

BUILD_TESTS=$([[ "$BUILD_TYPE" == "Debug" ]] && echo ON || echo OFF)
ENABLE_SCOREC=$([[ "${HOME}" == "/home/maxim" ]] && echo OFF || echo ON)

# Load modules only if the module command exists
if command -v module >/dev/null 2>&1; then
  module load gcc/12.3.0-iil3lno mpich/4.1.1-xpoyz4t cmake/3.26.3-xxgzxlv pumi catch2
fi


mkdir -p build

cmake -S . -B build \
 --log-level=VERBOSE \
 -DCMAKE_BUILD_TYPE=${BUILD_TYPE} \
 -DBUILD_TESTING=${BUILD_TESTS} \
 -DMFEM_ROOT=${HOME}/externals/ \
 -DENABLE_SCOREC=${ENABLE_SCOREC} \
 -DCMAKE_PREFIX_PATH="${HOME}/externals/mp-units/2.5.0;${HOME}/externals/" 
