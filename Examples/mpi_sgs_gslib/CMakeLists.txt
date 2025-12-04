cmake_minimum_required(VERSION 3.16)
project(mpi_sgs_example)

set(CMAKE_CXX_STANDARD 17)
set(CMAKE_CXX_STANDARD_REQUIRED ON)

# Options - MPI and OpenMP are optional for easier testing
option(USE_MPI "Enable MPI support" OFF)
option(USE_OPENMP "Enable OpenMP support" OFF)
option(USE_CINOLIB "Enable cinolib support for mesh-based SGS" OFF)

# Find Armadillo (always required)
find_package(Armadillo REQUIRED)

# Define compile definitions
add_definitions(-DGEOSTATSLIB_USES_ARMADILLO)

# MPI support (optional)
if(USE_MPI)
    find_package(MPI REQUIRED)
    add_definitions(-DGEOSTATSLIB_USES_MPI)
    include_directories(${MPI_CXX_INCLUDE_DIRS})
endif()

# OpenMP support (optional)
if(USE_OPENMP)
    find_package(OpenMP REQUIRED)
endif()

# Cinolib support (optional)
if(USE_CINOLIB)
    add_definitions(-DGEOSTATSLIB_USES_CINOLIB)
    set(CINOLIB_INCLUDE_DIR "" CACHE PATH "Path to cinolib include directory")
    include_directories(${CINOLIB_INCLUDE_DIR})
endif()

# Include directories
include_directories(
    ${CMAKE_SOURCE_DIR}/../../include
    ${ARMADILLO_INCLUDE_DIRS}
)

# Copy the default GSLIB example dataset (from sGs_example) into the build dir
configure_file(../sGs_example/Data/data.dat data.dat COPYONLY)

# Create executable
add_executable(example_mpi_sgs example_mpi_sgs.cpp)

# Link libraries
target_link_libraries(example_mpi_sgs ${ARMADILLO_LIBRARIES})

if(USE_MPI)
    target_link_libraries(example_mpi_sgs ${MPI_CXX_LIBRARIES})
    target_compile_options(example_mpi_sgs PRIVATE ${MPI_CXX_COMPILE_FLAGS})
endif()

if(USE_OPENMP)
    target_link_libraries(example_mpi_sgs OpenMP::OpenMP_CXX)
endif()

# Installation
install(TARGETS example_mpi_sgs DESTINATION bin)

# Print configuration summary
message(STATUS "")
message(STATUS "========================================")
message(STATUS "SGS Example Configuration")
message(STATUS "========================================")
message(STATUS "Armadillo: ${ARMADILLO_LIBRARIES}")
if(USE_MPI)
    message(STATUS "MPI: ${MPI_CXX_LIBRARIES}")
else()
    message(STATUS "MPI: Disabled")
endif()
if(USE_OPENMP)
    message(STATUS "OpenMP: Enabled")
else()
    message(STATUS "OpenMP: Disabled")
endif()
if(USE_CINOLIB)
    message(STATUS "Cinolib: ${CINOLIB_INCLUDE_DIR}")
else()
    message(STATUS "Cinolib: Disabled")
endif()
message(STATUS "========================================")
message(STATUS "")
