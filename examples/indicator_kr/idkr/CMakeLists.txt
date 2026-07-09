cmake_minimum_required(VERSION 3.5)

project(idkr LANGUAGES CXX)

set(CMAKE_CXX_STANDARD 17)
set(CMAKE_CXX_STANDARD_REQUIRED ON)

set(CMAKE_INCLUDE_CURRENT_DIR ON)

if(APPLE)
    set(CMAKE_CXX_FLAGS "-stdlib=libc++")
endif()

configure_file(./data/test.dat test.dat COPYONLY)
configure_file(./data/data.dat data.dat COPYONLY)

set (USE_ARMADILLO ON)


#openMP
find_package(OpenMP REQUIRED)
if(APPLE)
    message("\nConfiguring OPENMP compiler variables\n")
    if (OPENMP_FOUND)
        message("\n************\nOPENMP Found")
        set (CMAKE_C_FLAGS "${CMAKE_C_FLAGS} ${OpenMP_C_FLAGS}")
        set (CMAKE_CXX_FLAGS "${CMAKE_CXX_FLAGS} ${OpenMP_CXX_FLAGS}")
        set (CMAKE_EXE_LINKER_FLAGS "${CMAKE_EXE_LINKER_FLAGS} ${OpenMP_EXE_LINKER_FLAGS}")
    endif()
    message("${CMAKE_CXX_FLAGS}\n")
    message("${CMAKE_EXE_LINKER_FLAGS}\n")
else()
    set(CMAKE_CXX_FLAGS "${CMAKE_CXX_FLAGS} -fopenmp")
endif()


#armadillo
if(DEFINED USE_ARMADILLO)
    add_definitions(-DGEOSTATSLIB_USES_ARMADILLO)
    find_package(Armadillo REQUIRED)
    include_directories(${ARMADILLO_INCLUDE_DIRS})
    link_directories(${ARMADILLO_LIBRARIES} ${LAPACK_LIBRARIES} )
endif(DEFINED USE_ARMADILLO)
if(EXISTS ${ARMADILLO_INCLUDE_DIRS})
    message("Armadillo found @ " ${ARMADILLO_INCLUDE_DIRS}\n)
    message("Armadillo lib found @ " ${ARMADILLO_LIBRARIES}\n)
endif()

include_directories( BEFORE "../../../include/")


add_executable(idkr main.cpp)


string(STRIP ${CMAKE_CXX_FLAGS} CMAKE_CXX_FLAGS)
target_link_libraries (${PROJECT_NAME} ${proj_lib_file} lapack blas ${ARMADILLO_LIBRARIES} ${CMAKE_CXX_FLAGS} OpenMP::OpenMP_CXX )
