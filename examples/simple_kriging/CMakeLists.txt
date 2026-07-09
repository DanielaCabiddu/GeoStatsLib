cmake_minimum_required(VERSION 3.9)

project(simple_kriging LANGUAGES CXX)

set(CMAKE_INCLUDE_CURRENT_DIR ON)

set(CMAKE_CXX_STANDARD 14)
set(CMAKE_CXX_STANDARD_REQUIRED ON)

if(APPLE)
    set(CMAKE_CXX_FLAGS "-std=c++14 -stdlib=libc++")
endif()

#set (USE_PCL OFF)
set (USE_ARMADILLO ON)
set (USE_PROJ OFF)


find_package(OpenMP REQUIRED)
if(APPLE)
    message("\nConfiguring OPENMP compiler variables\n")
    if (OPENMP_FOUND)

      #  set (CMAKE_C_FLAGS "${CMAKE_C_FLAGS} ${OpenMP_C_FLAGS}")
        set (CMAKE_CXX_FLAGS "${CMAKE_CXX_FLAGS} -Xpreprocessor -fopenmp /usr/local/lib/libomp.dylib -I /usr/local/include/")
        set (CMAKE_EXE_LINKER_FLAGS "${CMAKE_EXE_LINKER_FLAGS} ${OpenMP_EXE_LINKER_FLAGS}")
    endif()
    message(""OPENMP """${CMAKE_CXX_FLAGS}")
    message("OPENMP EXE" "${CMAKE_EXE_LINKER_FLAGS}")
else()
    set(CMAKE_CXX_FLAGS "${CMAKE_CXX_FLAGS} -fopenmp")
endif()

#armadillo
if(DEFINED USE_ARMADILLO)
    add_definitions(-DGEOSTATSLIB_USES_ARMADILLO)
    find_package(Armadillo REQUIRED)
    include_directories(${ARMADILLO_INCLUDE_DIRS})
    link_libraries(${ARMADILLO_LIBRARIES} ${LAPACK_LIBRARIES} )
endif(DEFINED USE_ARMADILLO)
if(EXISTS ${ARMADILLO_INCLUDE_DIRS})
    message("Armadillo found @ " ${ARMADILLO_INCLUDE_DIRS}\n)
    message("Armadillo lib found @ " ${ARMADILLO_LIBRARIES}\n)
endif()

include_directories( BEFORE "../../include/")

add_executable(simple_kriging main.cpp)

string(STRIP ${CMAKE_CXX_FLAGS} CMAKE_CXX_FLAGS)
target_link_libraries (${PROJECT_NAME} ${PCL_LIBRARIES} ${proj_lib_file} lapack blas OpenMP::OpenMP_CXX)
