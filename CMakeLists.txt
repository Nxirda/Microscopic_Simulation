cmake_minimum_required(VERSION 3.16)
project(Lennard-Jones LANGUAGES Fortran DESCRIPTION "3D atoms interaction simulation")

set(CMAKE_COLOR_DIAGNOSTICS ON)
set(CMAKE_FORTRAN_STANDARD 18)

set(FORTRAN_COMPILER "gfortran")

# Only tested with gfortran
if (FORTRAN_COMPILER STREQUAL "gfortran")
    set(CMAKE_Fortran_COMPILER "gfortran")
    set(CMAKE_Fortran_FLAGS_RELEASE "-O3 -march=native")
    set(CMAKE_Fortran_FLAGS_DEBUG "-O0 -g -Wall -Wextra")
    set(CMAKE_Fortran_LINK_FLAGS_RELEASE "-flto")
    set(CMAKE_Fortran_LINK_FLAGS_DEBUG "")
else ()
    message(FATAL_ERROR "Invalid Fortran compiler specified: ${FORTRAN_COMPILER}")
endif ()

add_executable(Simulation.exe Simulation.f90 IO_Handler.f90 CL_Parser.f90 Utils.f90 Constants.f90 Vec3.f90)
