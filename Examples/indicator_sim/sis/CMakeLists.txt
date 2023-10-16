cmake_minimum_required(VERSION 3.5)

project(sis LANGUAGES CXX)

set(CMAKE_CXX_STANDARD 20)
set(CMAKE_CXX_STANDARD_REQUIRED ON)

set(CMAKE_INCLUDE_CURRENT_DIR ON)

if(APPLE)
    set(CMAKE_CXX_FLAGS "-stdlib=libc++")
endif()

configure_file(./data/test.dat test.dat COPYONLY)
configure_file(./data/data.dat data.dat COPYONLY)

add_definitions(-DGEOSTATLIB_USES_FLANN)

set (USE_ARMADILLO ON)
set (GEOSTATLIB_USES_FLANN ON)


find_package(PkgConfig REQUIRED)
pkg_check_modules(LZ4 REQUIRED liblz4)
#find_package(LZ4)

#openMP
#####
# OpenMP
#find_package(OpenMP)
find_package(OpenMP REQUIRED)
if(APPLE)
    message("\nConfiguring OPENMP compiler variables\n")
    if (OPENMP_FOUND)

       #set (CMAKE_C_FLAGS "${CMAKE_C_FLAGS} ${OpenMP_C_FLAGS}")
       set (OpenMP_CXX_FLAGS "-Xpreprocessor -fopenmp /usr/local/lib/libomp.dylib -I /usr/local/include/")
       set (OpenMP_CXX_LIB_NAMES "libomp")
       #set (CMAKE_CXX_FLAGS "${CMAKE_CXX_FLAGS}")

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


add_executable(sis main.cpp)


string(STRIP ${CMAKE_CXX_FLAGS} CMAKE_CXX_FLAGS)
target_link_libraries (${PROJECT_NAME} ${proj_lib_file} lapack blas ${LZ4_LINK_LIBRARIES} ${ARMADILLO_LIBRARIES} ${CMAKE_CXX_FLAGS} )
