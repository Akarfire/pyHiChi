add_subdirectory(Core)
add_subdirectory(Modules/Particle)
add_subdirectory(Modules/Field)
add_subdirectory(pyHiChi)

if (USE_TESTS)
<<<<<<< HEAD
   add_subdirectory(UnitTests)
   add_subdirectory(MPI_Tests)
endif()

if (USE_PTESTS)
   add_subdirectory(PerformanceTests)
   add_subdirectory(MPI_PerformanceTests)
endif()

add_subdirectory(MPI)
=======
	add_subdirectory(UnitTests)
endif()

if (USE_PTESTS)
	add_subdirectory(PerformanceTests)
endif()
>>>>>>> 1dd99c9b478d1b7e7753c70cdc890f320f88cb26
