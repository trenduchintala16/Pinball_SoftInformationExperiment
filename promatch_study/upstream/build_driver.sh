#!/usr/bin/env bash
# Build the A3 driver against the unmodified upstream objects (third_party/promatch_build must exist:
#   mkdir -p third_party/promatch_build && cd third_party/promatch_build &&
#   cmake ../Promatch -DCMAKE_BUILD_TYPE=Release && make -j 16 promatch)
set -euo pipefail
cd "$(dirname "$0")/../.."
U=third_party/Promatch; B=third_party/promatch_build; O=$B/CMakeFiles/promatch.dir/PromatchPredecoder/src
MPI=/usr/lib/x86_64-linux-gnu/openmpi
g++ -O3 -DNDEBUG -std=gnu++17 -march=native -pthread -DHOME_DIRECTORY=\"$PWD/$U\" \
  -I$U/PromatchPredecoder/include -I$MPI/include/openmpi -I$MPI/include -I$U/quarch/include \
  -I$U/quarch/stim/src -I$U/quarch/blossom5/. \
  promatch_study/upstream/driver.cpp \
  $O/predecoder.cpp.o $O/experiments.cpp.o $O/predecoding_graph_helper.cpp.o $O/syndrome_surgery.cpp.o \
  $O/bucket_based_simulation.cpp.o $O/error_event.cpp.o $O/bb_benchmark.cpp.o \
  -o $B/pm_driver -Wl,-rpath,$MPI/lib $B/quarch/libquarch.a $MPI/lib/libmpi.so $MPI/lib/libmpi_cxx.so \
  $B/quarch/stim/out/libstim.a $B/quarch/blossom5/libblossom5.a -lrt
echo "built $B/pm_driver"
