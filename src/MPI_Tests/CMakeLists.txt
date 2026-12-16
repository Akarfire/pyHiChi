cmake_minimum_required(VERSION 4.2)

project(mpi_tests)

set(CMAKE_CXX_STANDARD 17)

set(TESTS_INCLUDE_DIRS
	include
	../../3rdparty/google/googletest/googletest/include
	../Core/include
	../Modules/Particle/include
	../Modules/Field/include
    ../MPI/include
)
set(TESTS_HEADER_DIR include)
set(TESTS_SOURCE_DIR src)

file(GLOB_RECURSE mpi_tests_includes CONFIGURE_DEPENDS "${TESTS_HEADER_DIR}/*.h*")
file(GLOB_RECURSE mpi_tests_sources CONFIGURE_DEPENDS "${TESTS_SOURCE_DIR}/*.c*")

file(GLOB_RECURSE MPI_SOURCES "../MPI/src/*.cpp")

add_executable(mpi_tests ${mpi_tests_sources} ${mpi_tests_includes} ${MPI_SOURCES})

target_include_directories(mpi_tests PUBLIC ${TESTS_INCLUDE_DIRS})
target_link_libraries(mpi_tests PUBLIC gtest ${FFT_TARGET})
if (USE_MPI)
	target_link_libraries(mpi_tests PUBLIC MPI::MPI_CXX)
endif()
if (USE_OMP)
    target_link_libraries(mpi_tests PUBLIC OpenMP::OpenMP_CXX)
endif()

set_target_properties(gtest PROPERTIES FOLDER UnitTests)
set_target_properties(mpi_tests PROPERTIES FOLDER UnitTests)
