cmake_minimum_required(VERSION 3.5)

project(sGs_example LANGUAGES CXX)

set(CMAKE_CXX_STANDARD 14)
set(CMAKE_CXX_STANDARD_REQUIRED ON)
if(APPLE)
    set(CMAKE_CXX_FLAGS "-std=c++14 -stdlib=libc++")
endif()

configure_file(./data/data.dat data.dat COPYONLY)

#openMP
find_package(OpenMP REQUIRED)
if(APPLE)
    message("\nConfiguring OPENMP compiler variables\n")
    if (OPENMP_FOUND)
       # set (CMAKE_C_FLAGS "${CMAKE_C_FLAGS} ${OpenMP_C_FLAGS}")
       set (OpenMP_CXX_FLAGS "-Xpreprocessor -fopenmp /usr/local/lib/libomp.dylib -I /usr/local/include/")
       set (OpenMP_CXX_LIB_NAMES "libomp")
       set (CMAKE_CXX_FLAGS "${CMAKE_CXX_FLAGS} -Xpreprocessor -fopenmp /usr/local/lib/libomp.dylib -I /usr/local/include/")

        set (CMAKE_EXE_LINKER_FLAGS "${CMAKE_EXE_LINKER_FLAGS} ${OpenMP_EXE_LINKER_FLAGS}")
    endif()
    message("${CMAKE_CXX_FLAGS}\n")
    message("${CMAKE_EXE_LINKER_FLAGS}\n")
else()
    set(CMAKE_CXX_FLAGS "${CMAKE_CXX_FLAGS} -fopenmp")
endif()


add_definitions(-DGEOSTATSLIB_USES_ARMADILLO)
find_package(Armadillo REQUIRED)
include_directories(${ARMADILLO_INCLUDE_DIRS})

#include_directories( BEFORE "/Library/Developer/CommandLineTools/SDKs/MacOSX.sdk/usr/include/c++/v1")
include_directories( BEFORE "../../include/")
include_directories( BEFORE "../../external/geostatslib/include/")

add_executable(sGs_example main.cpp)

target_link_libraries (${PROJECT_NAME} ${ARMADILLO_LIBRARIES} OpenMP::OpenMP_CXX)
