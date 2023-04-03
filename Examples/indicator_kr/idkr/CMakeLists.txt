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
if(APPLE)
    message("\nConfiguring OPENMP compiler variables\n")
    # Find OpenMP

    if(CMAKE_C_COMPILER_ID MATCHES "Clang")
        set(OpenMP_C "${CMAKE_C_COMPILER}")
        set(OpenMP_C_FLAGS "-Xclang -fopenmp /usr/local/Cellar/libomp/15.0.6/lib/libomp.dylib -I /usr/local/include/")
        set(OpenMP_C_LIB_NAMES "omp") #"libomp" "libgomp" "libiomp5"
        set(OpenMP_omp_LIBRARY ${OpenMP_C_LIB_NAMES})
        set(OpenMP_libomp_LIBRARY ${OpenMP_C_LIB_NAMES})
        set(OpenMP_libgomp_LIBRARY ${OpenMP_C_LIB_NAMES})
        set(OpenMP_libiomp5_LIBRARY ${OpenMP_C_LIB_NAMES})
    endif()
    if(CMAKE_CXX_COMPILER_ID MATCHES "Clang")
        set(OpenMP_CXX "${CMAKE_CXX_COMPILER}")
        #set(OpenMP_CXX_FLAGS "-Xclang -fopenmp -lomp -Wno-unused-command-line-argument")
        set(OpenMP_CXX_FLAGS "-Xpreprocessor -fopenmp /opt/homebrew/Cellar/libomp/15.0.7/lib/libomp.dylib -I /usr/local/include/")
        set (OpenMP_CXX_LIB_NAMES "libomp")
        set(OpenMP_CXX_LIB_NAMES "omp")
        set(OpenMP_omp_LIBRARY ${OpenMP_CXX_LIB_NAMES})
        set(OpenMP_libomp_LIBRARY ${OpenMP_CXX_LIB_NAMES})
        set(OpenMP_libgomp_LIBRARY ${OpenMP_CXX_LIB_NAMES})
        set(OpenMP_libiomp5_LIBRARY ${OpenMP_CXX_LIB_NAMES})
    endif()
    find_package(OpenMP REQUIRED)
    if (OPENMP_FOUND)

        include_directories("/opt/homebrew/Cellar/libomp/15.0.7/include")
        link_directories("/opt/homebrew/Cellar/libomp/15.0.7/lib/")

        set (CMAKE_C_FLAGS "${CMAKE_C_FLAGS} ${OpenMP_C_FLAGS}")
        set (CMAKE_CXX_FLAGS "${CMAKE_CXX_FLAGS} ${OpenMP_CXX_FLAGS}")
        set (CMAKE_EXE_LINKER_FLAGS "${CMAKE_EXE_LINKER_FLAGS} ${OpenMP_EXE_LINKER_FLAGS} -lomp")

        # set (CMAKE_EXE_LINKER_FLAGS "${CMAKE_EXE_LINKER_FLAGS} ${OpenMP_EXE_LINKER_FLAGS}")
    endif(OPENMP_FOUND)

    message("${OpenMP_libomp_LIBRARY}")
    message("${CMAKE_CXX_FLAGS}\n")
    message("CMAKE LINKER ${CMAKE_EXE_LINKER_FLAGS}\n")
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
target_link_libraries (${PROJECT_NAME} ${proj_lib_file} lapack blas ${ARMADILLO_LIBRARIES} ${CMAKE_CXX_FLAGS} )
