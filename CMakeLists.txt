cmake_minimum_required(VERSION 3.12)

project(m-beidou-sdr-sim)

include_directories(${CMAKE_SOURCE_DIR})

add_compile_options(-O3)

# Main executable
add_executable(run src/main.c src/util.c)
target_link_libraries(run PRIVATE m)

# Test executable
add_executable(test_runner test/test.c src/util.c)
target_link_libraries(test_runner PRIVATE m)

enable_testing()
add_test(NAME unit_tests COMMAND test_runner)
