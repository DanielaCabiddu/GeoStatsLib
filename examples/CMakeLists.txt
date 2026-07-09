project(GeoStatsLib-Examples)

set (CMAKE_BINARY_DIR ${CMAKE_SOURCE_DIR}/bin)
set (CMAKE_RUNTIME_OUTPUT_DIRECTORY ${CMAKE_BINARY_DIR})


##add all subdirectories in the examples folder
add_subdirectory(histogram_smoothing)
add_subdirectory(indicator_kr/idkr)
add_subdirectory(indicator_sim/sis)
add_subdirectory(mpi_sgs)
add_subdirectory(mpi_sgs_gslib)
add_subdirectory(ordinary_kriging)
add_subdirectory(sGs_example)   
add_subdirectory(simple_kriging)