cmake_minimum_required(VERSION 3.16)
project(Molecular_Simulation LANGUAGES Fortran DESCRIPTION "3D molecules interaction simulation")

set(CMAKE_COLOR_DIAGNOSTICS ON)
set(CMAKE_FORTRAN_STANDARD 18)
set(CMAKE_FORTRAN_STANDARD_REQUIRED ON)

set(FORTRAN_COMPILER "gfortran")

# Only tested with gfortran
if (FORTRAN_COMPILER STREQUAL "gfortran")
    set(CMAKE_Fortran_COMPILER "gfortran")
    set(CMAKE_Fortran_FLAGS_RELEASE "-O3 -march=native")
    set(CMAKE_Fortran_FLAGS_DEBUG "-O0 -g3 -Wall -Wextra -Wpedantic -Wconversion")
    set(CMAKE_Fortran_LINK_FLAGS_RELEASE "-flto")
    set(CMAKE_Fortran_LINK_FLAGS_DEBUG "")
else ()
    message(FATAL_ERROR "Invalid Fortran compiler specified: ${FORTRAN_COMPILER}")
endif ()

add_subdirectory(src)
add_executable(Simulation.exe src/Simulation.f90)
target_link_libraries(Simulation.exe PRIVATE simulation::utils)
