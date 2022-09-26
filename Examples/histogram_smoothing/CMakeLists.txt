cmake_minimum_required(VERSION 3.5)

project(histogram_smoothing LANGUAGES CXX)

set(CMAKE_CXX_STANDARD 17)
set(CMAKE_CXX_STANDARD_REQUIRED ON)

include_directories( BEFORE "../../include/")


add_executable(histogram_smoothing main.cpp)

install(TARGETS histogram_smoothing
    LIBRARY DESTINATION ${CMAKE_INSTALL_LIBDIR})
