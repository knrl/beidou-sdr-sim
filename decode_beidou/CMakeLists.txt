cmake_minimum_required(VERSION 3.12) # version can be different

set(CMAKE_CXX_STANDARD 17)

project(my_cpp_project) #name of your project

add_executable(run main.cpp src/beidou_subframe.cpp src/navigation_engine.cpp) # add this executable

target_link_libraries(run PRIVATE gtest) # link google test to this executable
