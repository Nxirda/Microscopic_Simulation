add_library(simulation
            SHARED
            Utils.f90
            CL_Parser.f90
            IO_Handler.f90
            Constants.f90
            Vec3.f90)

# The build interface is used to retrieve .mod files
target_include_directories(simulation
    PUBLIC
    $<BUILD_INTERFACE:${CMAKE_CURRENT_BINARY_DIR}>)

target_link_libraries(simulation
    PUBLIC OpenMP::OpenMP_Fortran
)

#target_link_libraries (for OpenMP/MPI after)

add_library(simulation::utils ALIAS simulation)
