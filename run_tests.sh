#!/bin/bash
# Builds the depression hierarchy with its programs and runs every test. Run from the top of the repository:
#     ./run_tests.sh [build folder]
# The first time, fetch RichDEM:  git submodule update --init --recursive
# Without GDAL only the library's own tests are built. Tests under real MPI are added where MPI is found.
set -e
build=${1:-build/tests}
cmake -S . -B "$build" -DCMAKE_BUILD_TYPE=Release
cmake --build "$build" -j "$(nproc)"
cd "$build"
ctest -j "$(nproc)" --output-on-failure
