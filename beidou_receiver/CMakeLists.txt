cmake_minimum_required(VERSION 3.10)
project(beidou-b1i-receiver CXX)

set(CMAKE_CXX_STANDARD 17)
set(CMAKE_CXX_STANDARD_REQUIRED ON)

# Find FFTW3 (single precision)
find_package(PkgConfig REQUIRED)
pkg_check_modules(FFTW3F REQUIRED fftw3f)

add_executable(receiver
    src/main.cc
    src/file_reader.cc
    src/beidou_b1i_code.cc
    src/acquisition.cc
    src/tracking.cc
    src/telemetry_decoder.cc
    src/observables.cc
    src/pvt_solver.cc
)

target_include_directories(receiver PRIVATE src ${FFTW3F_INCLUDE_DIRS})
target_link_libraries(receiver PRIVATE ${FFTW3F_LIBRARIES})
target_compile_options(receiver PRIVATE -Wall -Wextra -O2)
