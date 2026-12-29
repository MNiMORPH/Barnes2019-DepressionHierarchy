cmake_minimum_required (VERSION 3.9)

project(dephier)

# THE LIBRARY is headers alone: the target `dephier`. It needs RichDEM's headers, which whoever links it provides: this
# repository's own copy when it is built by itself, and a project that takes this one in (add_subdirectory) its own.
# dephier.hpp needs C++17; network_hierarchy.hpp and network_of_cells.hpp need C++20.
add_library(dephier INTERFACE)
target_include_directories(dephier INTERFACE
  $<BUILD_INTERFACE:${CMAKE_CURRENT_SOURCE_DIR}/include>
  $<INSTALL_INTERFACE:include>)
target_compile_features(dephier INTERFACE cxx_auto_type cxx_std_17)
install(DIRECTORY include/dephier DESTINATION include)

# THE PROGRAMS AND TESTS, with this repository's own RichDEM: built when this is the project being built, and not when
# another project has taken it in for the headers, unless that project asks.
if(CMAKE_SOURCE_DIR STREQUAL CMAKE_CURRENT_SOURCE_DIR)
  set(DEPHIER_IS_TOP_LEVEL ON)
else()
  set(DEPHIER_IS_TOP_LEVEL OFF)
endif()
option(DEPHIER_BUILD_TOOLS "Build the depression hierarchy's programs and tests, with its own copy of RichDEM" ${DEPHIER_IS_TOP_LEVEL})
if(NOT DEPHIER_BUILD_TOOLS)
  return()
endif()

# Most programs and tests read rasters with GDAL. Without it (-DUSE_GDAL=OFF, or none found) the library's own tests are built.
option(USE_GDAL "Build the programs and tests that read rasters with GDAL" ON)

enable_testing()

list(APPEND CMAKE_MODULE_PATH ${CMAKE_CURRENT_SOURCE_DIR}/cmake)

find_package(GDAL)

# RichDEM's own unit tests are its own to run: left on, they would join this project's tests without being built.
set(WITH_TESTS OFF)
add_subdirectory(submodules/richdem EXCLUDE_FROM_ALL)

include_directories(submodules)

# The hierarchy of a network of cells (network_hierarchy.hpp), its builders, and the order of the sills. Compiled
# without GDAL, because a program that uses only the network path must not need it: hence richdem's own source and
# headers here, not the richdem target, which brings GDAL with it.
add_executable(network_hierarchy_test.exe tools/network_hierarchy_test.cpp submodules/richdem/src/richdem.cpp)
target_include_directories(network_hierarchy_test.exe PRIVATE include submodules/richdem/include)
target_compile_features(network_hierarchy_test.exe PRIVATE cxx_std_20)
target_compile_definitions(network_hierarchy_test.exe PRIVATE RICHDEM_NO_PROGRESS)
add_test(NAME network_hierarchy COMMAND network_hierarchy_test.exe ${CMAKE_CURRENT_SOURCE_DIR}/test_cases)

# The depressions that a tiled build gives the cells to (tools/dh_drainage.hpp), against the serial flood. Also without GDAL.
add_executable(tiled_drainage_test.exe tools/tiled_drainage_test.cpp submodules/richdem/src/richdem.cpp)
target_include_directories(tiled_drainage_test.exe PRIVATE include submodules/richdem/include)
target_compile_features(tiled_drainage_test.exe PRIVATE cxx_std_20)
target_compile_definitions(tiled_drainage_test.exe PRIVATE RICHDEM_NO_PROGRESS)
add_test(NAME tiled_drainage COMMAND tiled_drainage_test.exe ${CMAKE_CURRENT_SOURCE_DIR}/test_cases)

# The counts of choices that the ground leaves to position (tools/dh_by_position.hpp reports them). Also without GDAL.
add_executable(by_position_test.exe tools/by_position_test.cpp submodules/richdem/src/richdem.cpp)
target_include_directories(by_position_test.exe PRIVATE include submodules/richdem/include)
target_compile_features(by_position_test.exe PRIVATE cxx_std_20)
target_compile_definitions(by_position_test.exe PRIVATE RICHDEM_NO_PROGRESS)
add_test(NAME by_position COMMAND by_position_test.exe)

# Another project takes this one in with add_subdirectory, for the headers, and has a RichDEM of its own.
add_test(NAME taken_in_by_another_project
         COMMAND ${CMAKE_CTEST_COMMAND} --build-and-test ${CMAKE_CURRENT_SOURCE_DIR}/tools/as_dependency ${CMAKE_CURRENT_BINARY_DIR}/as_dependency
                 --build-generator ${CMAKE_GENERATOR} --test-command uses_it)
set_tests_properties(taken_in_by_another_project PROPERTIES PASS_REGULAR_EXPRESSION "2 depressions, 5 cells in filling order")

# The form in which a tiled build is compared with serial (tools/dh_canonical.hpp). Also without GDAL.
add_executable(canonical_test.exe tools/canonical_test.cpp submodules/richdem/src/richdem.cpp)
target_include_directories(canonical_test.exe PRIVATE include submodules/richdem/include)
target_compile_features(canonical_test.exe PRIVATE cxx_std_20)
target_compile_definitions(canonical_test.exe PRIVATE RICHDEM_NO_PROGRESS)
add_test(NAME canonical COMMAND canonical_test.exe)

# The hierarchy held to its rules by code that shares none with the library (tools/rules_check.py): every other test
# compares builds that share the rules' code. Rasters and networks, with and without ties. Also without GDAL.
add_executable(rules_check_dump.exe tools/rules_check_dump.cpp submodules/richdem/src/richdem.cpp)
target_include_directories(rules_check_dump.exe PRIVATE include tools submodules/richdem/include)
target_compile_features(rules_check_dump.exe PRIVATE cxx_std_20)
target_compile_definitions(rules_check_dump.exe PRIVATE RICHDEM_NO_PROGRESS)
find_package(Python3 COMPONENTS Interpreter)
if(Python3_Interpreter_FOUND)
  add_test(NAME rules_from_scratch
           COMMAND ${Python3_EXECUTABLE} ${CMAKE_CURRENT_SOURCE_DIR}/tools/rules_check.py $<TARGET_FILE:rules_check_dump.exe>
                   1 6000 free,levels,plain,zeros,net,biglevels,bigplain,bigzeros,bignet)
endif()

if(USE_GDAL AND GDAL_FOUND)
  add_executable(dephier.exe src/main.cpp)
  target_link_libraries(dephier.exe PRIVATE dephier richdem)

  add_executable(dephier_paper_tests.exe src/dephier_paper_tests.cpp)
  target_link_libraries(dephier_paper_tests.exe PRIVATE dephier richdem)
  target_compile_features(dephier_paper_tests.exe PUBLIC cxx_auto_type cxx_std_17)

  # Tooling for the distributed-build effort (see PARALLEL_DEPHIER_PLAN.md).
  add_executable(dephier_stats.exe tools/dephier_stats.cpp)
  target_link_libraries(dephier_stats.exe PRIVATE dephier richdem)

  # Counts the choices that the ground leaves open. flat_at_seam is small and level enough to check by eye.
  add_executable(dephier_ties.exe tools/dephier_ties.cpp)
  target_link_libraries(dephier_ties.exe PRIVATE dephier richdem)

  # Ties go by position, north and then west, so every program refuses a raster that is stored another way (tools/dh_read.hpp).
  # These are one map with four georeferences.
  add_test(NAME reads_north_up COMMAND dephier_ties.exe ${CMAKE_CURRENT_SOURCE_DIR}/test_cases/north_up.vrt -9999)
  foreach(way south_first east_first rotated)
    add_test(NAME refuses_${way} COMMAND dephier_ties.exe ${CMAKE_CURRENT_SOURCE_DIR}/test_cases/not_north_up_${way}.vrt -9999)
    set_tests_properties(refuses_${way} PROPERTIES PASS_REGULAR_EXPRESSION "is not north-up")
  endforeach()

  # A raster whose NoData is NaN: its NoData cells are ocean, as any other NoData is. The same map as north_up.vrt.
  add_test(NAME reads_nodata_that_is_nan COMMAND dephier_ties.exe ${CMAKE_CURRENT_SOURCE_DIR}/test_cases/nodata_is_nan.vrt -9999)
  set_tests_properties(reads_nodata_that_is_nan PROPERTIES PASS_REGULAR_EXPRESSION "ways out of leaf depressions   0 of 1[^0-9].*sloping cells                  0 of 1442")

  add_executable(dephier_flat_extent.exe tools/dephier_flat_extent.cpp)
  target_link_libraries(dephier_flat_extent.exe PRIVATE dephier richdem)

  # Proves the label-free three-field reconstruction of Barnes-2014's flat_mask (the equivalence
  # the ENH-1 distributed flat resolution is built on). See the file header + ENHANCEMENTS.md ENH-1.
  add_executable(flat_mask_reconstruct_test.exe tools/flat_mask_reconstruct_test.cpp)
  target_link_libraries(flat_mask_reconstruct_test.exe PRIVATE dephier richdem)
  add_test(NAME flat_mask_reconstruct COMMAND flat_mask_reconstruct_test.exe)

  # ENH-2 pit-only seeding flag (permit_without_baselevel_seed): a seedless bowl-interior tile must
  # throw with the flag off and flood from its pits with it on. Library-level, no GDAL needed.
  add_executable(bowl_interior_seed_test.exe tools/bowl_interior_seed_test.cpp)
  target_link_libraries(bowl_interior_seed_test.exe PRIVATE dephier richdem)
  add_test(NAME bowl_interior_seed COMMAND bowl_interior_seed_test.exe)

  find_package(Threads REQUIRED)
  add_executable(comm_smoke.exe tools/comm_smoke.cpp)
  target_include_directories(comm_smoke.exe PRIVATE ${CMAKE_CURRENT_SOURCE_DIR})
  target_link_libraries(comm_smoke.exe PRIVATE richdem Threads::Threads)
  add_test(NAME comm_thread_smoke COMMAND comm_smoke.exe)

  # Distributed DH on the thread-comm shim, diffed against a full-grid oracle in-binary
  # (PARALLEL_DEPHIER_ENGINEERING.md section 5, build order step 2; local-first design).
  add_executable(dephier_mpi.exe tools/dephier_mpi.cpp)
  target_include_directories(dephier_mpi.exe PRIVATE ${CMAKE_CURRENT_SOURCE_DIR})
  target_link_libraries(dephier_mpi.exe PRIVATE dephier richdem Threads::Threads)
  # Disable richdem's ProgressBar in the thread shim: it writes the shared std::cerr (format flags via
  # std::fixed) from every rank thread, which is a real data race on a global stream (harmless in effect
  # -- garbled progress output -- but a genuine race, and the source of the interleaved stderr). No
  # progress -> no race, and clean output. (Real MPI is one process per rank, so it doesn't need this.)
  target_compile_definitions(dephier_mpi.exe PRIVATE RICHDEM_NO_PROGRESS)

  # Thread-safety guard: a ThreadSanitizer build of the same shim. The thread backend runs one rank per
  # OS thread, so any code that isn't safe to run concurrently races here -- e.g. the fixed
  # GDALAllRegister() heap-corruption race, which TSan detects DETERMINISTICALLY (every run), unlike a
  # probabilistic stress loop. The wrapper runs with OMP_NUM_THREADS=1 and the target is built with
  # RICHDEM_NO_PROGRESS, which remove the two known non-bugs at the source (a libgomp reduction false
  # positive and the ProgressBar/std::cerr race) -- see thread_safety_tsan.sh for why suppressions aren't
  # used. Opt-in (a TSan build changes all compile/link flags -> use a SEPARATE build dir:
  # `cmake -DDH_BUILD_TSAN=ON ...`); local-only, like the MPI tests.
  option(DH_BUILD_TSAN "Build the ThreadSanitizer thread-safety test target (local; separate build)" OFF)
  if(DH_BUILD_TSAN)
    add_executable(dephier_mpi_tsan.exe tools/dephier_mpi.cpp)
    target_include_directories(dephier_mpi_tsan.exe PRIVATE ${CMAKE_CURRENT_SOURCE_DIR})
    target_compile_definitions(dephier_mpi_tsan.exe PRIVATE RICHDEM_NO_PROGRESS)
    target_compile_options(dephier_mpi_tsan.exe PRIVATE -fsanitize=thread -g -O1)
    # -fsanitize=thread on the link line too (via target_link_libraries for CMake < 3.13 compatibility).
    target_link_libraries(dephier_mpi_tsan.exe PRIVATE dephier richdem Threads::Threads -fsanitize=thread)
    add_test(NAME mpi_thread_safety
             COMMAND bash ${CMAKE_CURRENT_SOURCE_DIR}/tools/thread_safety_tsan.sh
                     $<TARGET_FILE:dephier_mpi_tsan.exe>
                     ${CMAKE_CURRENT_SOURCE_DIR}/test_cases/kerry_test10.dem 0 2,4,6,8)
  endif()

  # Same harness compiled against the real-MPI comm backend (one rank per process; run with
  # `mpirun -np <ntiles>`). Validates the tree on rank 0. Only built when MPI is available.
  find_package(MPI)
  if(MPI_CXX_FOUND)
    add_executable(dephier_mpi_real.exe tools/dephier_mpi.cpp)
    target_include_directories(dephier_mpi_real.exe PRIVATE ${CMAKE_CURRENT_SOURCE_DIR})
    target_compile_definitions(dephier_mpi_real.exe PRIVATE DH_USE_MPI)
    target_link_libraries(dephier_mpi_real.exe PRIVATE dephier richdem MPI::MPI_CXX)

    add_executable(comm_mpi_smoke.exe tools/comm_mpi_smoke.cpp)
    target_include_directories(comm_mpi_smoke.exe PRIVATE ${CMAKE_CURRENT_SOURCE_DIR})
    target_link_libraries(comm_mpi_smoke.exe PRIVATE richdem MPI::MPI_CXX)

    # MPI tests launch real processes via mpirun. --oversubscribe lets ranks exceed cores on a
    # dev box; these are local-only (CI has no MPI runtime, like the richdem-dependent tests).
    add_test(NAME comm_mpi_smoke
             COMMAND ${MPIEXEC_EXECUTABLE} ${MPIEXEC_NUMPROC_FLAG} 2 --oversubscribe
                     $<TARGET_FILE:comm_mpi_smoke.exe>)
    add_test(NAME mpi_real_tree_seam_2rank
             COMMAND ${MPIEXEC_EXECUTABLE} ${MPIEXEC_NUMPROC_FLAG} 2 --oversubscribe
                     $<TARGET_FILE:dephier_mpi_real.exe> ${CMAKE_CURRENT_SOURCE_DIR}/test_cases/edge_seam.dem -9999 20)
    add_test(NAME mpi_real_tree_interior_3rank
             COMMAND ${MPIEXEC_EXECUTABLE} ${MPIEXEC_NUMPROC_FLAG} 3 --oversubscribe
                     $<TARGET_FILE:dephier_mpi_real.exe> ${CMAKE_CURRENT_SOURCE_DIR}/test_cases/edge_interior.dem -9999 13,26)
    # The same under real MPI on maps full of ties and flats, in 2, 3 and 5 processes
    foreach(case "kerry_test10.dem 0 23" "kerry_test11.dem 0 7,14" "kerry_test4.dem 0 4" "flat_at_seam.dem -9999 4" "kerry_test10.dem 0 2,4,6,8")
      separate_arguments(args UNIX_COMMAND "${case}")
      list(GET args 0 dem)
      list(GET args 1 ocean)
      list(GET args 2 splits)
      string(REPLACE ".dem" "" name ${dem})
      string(REPLACE "," ";" cuts ${splits})
      list(LENGTH cuts ncuts)
      math(EXPR ranks "${ncuts}+1")
      string(REPLACE "," "_" at ${splits})
      add_test(NAME mpi_real_${name}_at_${at}
               COMMAND ${MPIEXEC_EXECUTABLE} ${MPIEXEC_NUMPROC_FLAG} ${ranks} --oversubscribe
                       $<TARGET_FILE:dephier_mpi_real.exe> ${CMAKE_CURRENT_SOURCE_DIR}/test_cases/${dem} ${ocean} ${splits})
    endforeach()
  endif()

  # The tiled builds exit 0 iff they equal the serial build: every cell's leaf depression, the tree with its volumes, and the
  # flow directions (tools/dh_check.hpp). 2 and 3 ranks; a pit on, near, and away from a seam.
  foreach(mode seam offset interior)
    add_test(NAME mpi_pipeline_${mode}_2rank
             COMMAND dephier_mpi.exe ${CMAKE_CURRENT_SOURCE_DIR}/test_cases/edge_${mode}.dem -9999 20)
    add_test(NAME mpi_pipeline_${mode}_3rank
             COMMAND dephier_mpi.exe ${CMAKE_CURRENT_SOURCE_DIR}/test_cases/edge_${mode}.dem -9999 13,26)
  endforeach()

  add_executable(dephier_selfcheck.exe tools/dephier_selfcheck.cpp)
  target_link_libraries(dephier_selfcheck.exe PRIVATE dephier richdem)

  add_executable(dephier_stitch.exe tools/dephier_stitch.cpp)
  target_link_libraries(dephier_stitch.exe PRIVATE dephier richdem)

  # The same for the in-process stitch.
  foreach(mode seam offset interior)
    add_test(
      NAME    stitch_edge_${mode}
      COMMAND dephier_stitch.exe ${CMAKE_CURRENT_SOURCE_DIR}/test_cases/edge_${mode}.dem -9999 20
    )
  endforeach()

  # The same on DEMs that each broke a tiled build once, or that are mostly flats. No case may differ from serial, so the exit
  # code is the test.
  #   testdem8: NoData that counts as ocean, beside a basin (1); a rim cut by a seam (3)
  #   corsica: a coast across a seam
  #   kerry_test2, 4, 9, 10, 11: ties between outlets, flats wider than a tile, five tiles
  #   flat_at_seam: small flats at a seam. pit_at_first_cell: a pit whose number is 0, as the ocean's label is.
  set(TILED_CASES "testdem8.dem 0 1" "testdem8.dem 0 3" "kerry_test2.dem 0 2" "kerry_test4.dem 0 4" "kerry_test4.dem 0 5"
                  "kerry_test9.dem 0 7" "kerry_test10.dem 0 2,4,6,8" "kerry_test10.dem 0 23" "kerry_test11.dem 0 7"
                  "kerry_test10.dem 0 1,2,3,4,5,6,7,8,9,10,11,12"
                  "flat_at_seam.dem -9999 4" "pit_at_first_cell.dem -9999 4")
  foreach(tool stitch mpi)
    foreach(case ${TILED_CASES})
      separate_arguments(args UNIX_COMMAND "${case}")
      list(GET args 0 dem)
      list(GET args 1 ocean)
      list(GET args 2 splits)
      string(REPLACE ".dem" "" name ${dem})
      string(REPLACE "," "_" at ${splits})
      add_test(NAME ${tool}_${name}_at_${at}
               COMMAND dephier_${tool}.exe ${CMAKE_CURRENT_SOURCE_DIR}/test_cases/${dem} ${ocean} ${splits})
    endforeach()
    add_test(NAME ${tool}_corsica_at_78
             COMMAND dephier_${tool}.exe ${CMAKE_CURRENT_SOURCE_DIR}/examples/corsica/corsica.tif 0 78)
  endforeach()

  # The same tree at different tilings, without reference to serial (tools/check_split_invariance.sh).
  foreach(n 7 10)
    add_test(NAME split_invariance_kerry${n}
             COMMAND ${CMAKE_CURRENT_SOURCE_DIR}/tools/check_split_invariance.sh
                     $<TARGET_FILE:dephier_stitch.exe> ${CMAKE_CURRENT_SOURCE_DIR}/test_cases/kerry_test${n}.dem 0 2 3 5 7)
  endforeach()

  install(TARGETS dephier.exe DESTINATION bin)
  install(TARGETS dephier_paper_tests.exe DESTINATION bin)
  install(TARGETS dephier_stats.exe DESTINATION bin)
else()
  message(WARNING "GDAL is required to build the DepHier example programs; it is not needed to use the DepHier library in another project.")
endif()
