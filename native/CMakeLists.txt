cmake_minimum_required(VERSION 3.16)
project(auralis_native CXX)

if(NOT CMAKE_SYSTEM_NAME STREQUAL "Linux")
  message(FATAL_ERROR "Auralis requires Linux")
endif()

set(CMAKE_CXX_STANDARD 17)
set(CMAKE_CXX_STANDARD_REQUIRED ON)
if(NOT CMAKE_BUILD_TYPE)
  set(CMAKE_BUILD_TYPE Release)
endif()

add_library(auralis SHARED src/aur_native.cpp src/aur_grid.cpp)
# Keep the CPU solver and CUDA emulation bit-identical on AArch64.
target_compile_options(auralis PRIVATE -O3 -ffp-contract=off)
find_package(Threads REQUIRED)
target_link_libraries(auralis PRIVATE Threads::Threads)

string(TOLOWER "${CMAKE_SYSTEM_PROCESSOR}" AUR_ARCH)
if(AUR_ARCH MATCHES "amd64|x86_64")
  set(AUR_ARCH "x86_64")
elseif(AUR_ARCH MATCHES "arm64|aarch64")
  set(AUR_ARCH "aarch64")
endif()

set(AUR_OUT "${CMAKE_CURRENT_SOURCE_DIR}/../auralis/lib/linux-${AUR_ARCH}")
# -DAURALIS_LIB_DIR=<absolute dir> redirects the output, as the pip build does
if(AURALIS_LIB_DIR)
  file(TO_CMAKE_PATH "${AURALIS_LIB_DIR}" AUR_OUT)
endif()
set_target_properties(auralis PROPERTIES
  LIBRARY_OUTPUT_DIRECTORY "${AUR_OUT}"
  LIBRARY_OUTPUT_DIRECTORY_RELEASE "${AUR_OUT}"
  PREFIX "lib"
  OUTPUT_NAME "auralis")

message(STATUS "Auralis: the library will be written to ${AUR_OUT}")
