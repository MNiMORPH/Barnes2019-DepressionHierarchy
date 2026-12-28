# A project that takes the depression hierarchy in for its headers, as another model would, with a RichDEM target of its own
# under the same name. The test `taken_in_by_another_project` configures and builds this; it failed while this repository's
# CMakeLists.txt always built its own RichDEM and its programs.
cmake_minimum_required(VERSION 3.9)
project(uses_dephier CXX)

set(DEPHIER_DIR ${CMAKE_CURRENT_SOURCE_DIR}/../..)
add_library(richdem INTERFACE)
target_include_directories(richdem INTERFACE ${DEPHIER_DIR}/submodules/richdem/include)

add_subdirectory(${DEPHIER_DIR} dephier)

add_executable(uses_it uses_it.cpp ${DEPHIER_DIR}/submodules/richdem/src/richdem.cpp)
target_link_libraries(uses_it PRIVATE dephier richdem)
target_compile_features(uses_it PRIVATE cxx_std_20)
target_compile_definitions(uses_it PRIVATE RICHDEM_NO_PROGRESS)
