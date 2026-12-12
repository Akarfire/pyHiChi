cmake_minimum_required(VERSION 4.2)

project(mpi_perf_tests)

set(CMAKE_CXX_STANDARD 17)

set(MPI_PTESTS_INCLUDE_DIRS
	include
	../../3rdparty/google/googletest/googletest/include
	../Core/include
	../Modules/Particle/include
	../Modules/Field/include
    ../MPI/include
)
set(MPI_PTESTS_HEADER_DIR include)
set(MPI_PTESTS_SOURCE_DIR src)

file(GLOB_RECURSE MPI_PTESTS_includes CONFIGURE_DEPENDS "${MPI_PTESTS_HEADER_DIR}/*.h*")
file(GLOB_RECURSE MPI_SOURCES "../MPI/src/*.cpp")

add_executable(mpi_perf_tests
    src/testMPI_PerfFields.cpp
    ${MPI_SOURCES}
)

target_include_directories(mpi_perf_tests PUBLIC ${MPI_PTESTS_INCLUDE_DIRS})
target_link_libraries(mpi_perf_tests PUBLIC benchmark ${FFT_TARGET})
if (USE_MPI)
	target_link_libraries(mpi_perf_tests PUBLIC MPI::MPI_CXX)
endif()
if (USE_OMP)
    target_link_libraries(mpi_perf_tests PUBLIC OpenMP::OpenMP_CXX)
endif()


project(reference_perf_test)

add_executable(reference_perf_test
    src/test_PerfFields_Reference.cpp
    ${MPI_SOURCES}
)

target_include_directories(reference_perf_test PUBLIC ${MPI_PTESTS_INCLUDE_DIRS})
target_link_libraries(reference_perf_test PUBLIC benchmark ${FFT_TARGET})
if (USE_MPI)
	target_link_libraries(reference_perf_test PUBLIC MPI::MPI_CXX)
endif()
if (USE_OMP)
    target_link_libraries(reference_perf_test PUBLIC OpenMP::OpenMP_CXX)
endif()

set_target_properties(benchmark PROPERTIES FOLDER UnitTests)
set_target_properties(mpi_perf_tests PROPERTIES FOLDER UnitTests)
set_target_properties(reference_perf_test PROPERTIES FOLDER UnitTests)