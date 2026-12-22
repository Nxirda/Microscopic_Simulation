cmake_minimum_required(VERSION 3.16)
project(Molecular_Simulation LANGUAGES Fortran DESCRIPTION "3D molecules interaction simulation")

set(CMAKE_COLOR_DIAGNOSTICS ON)

# Default to an optimized build when no build type is given,
# otherwise a plain `cmake -S . -B Build` yields an unoptimized
# binary with no warning flags.
if(NOT CMAKE_BUILD_TYPE)
    set(CMAKE_BUILD_TYPE Release CACHE STRING
        "Build type: Release, Debug, RelWithDebInfo, MinSizeRel" FORCE)
    message(STATUS "No CMAKE_BUILD_TYPE specified, defaulting to Release")
endif()

set(FORTRAN_COMPILER "gfortran")

# Only tested with gfortran
if (FORTRAN_COMPILER STREQUAL "gfortran")
    set(CMAKE_Fortran_COMPILER "gfortran")
    # CMake has no Fortran standard setting, so pass the flag directly
    set(CMAKE_Fortran_FLAGS "${CMAKE_Fortran_FLAGS} -std=f2018")
    set(CMAKE_Fortran_FLAGS_RELEASE "-g -O3 -march=native")
    set(CMAKE_Fortran_FLAGS_DEBUG "-O0 -g3 -Wall -Wextra -Wpedantic -Wconversion")
    set(CMAKE_Fortran_LINK_FLAGS_RELEASE "-flto")
    set(CMAKE_Fortran_LINK_FLAGS_DEBUG "")
else ()
    message(FATAL_ERROR "Invalid Fortran compiler specified: ${FORTRAN_COMPILER}")
endif ()

find_package(OpenMP REQUIRED)

add_subdirectory(src)
add_executable(Simulation.exe src/Simulation.f90)
target_link_libraries(Simulation.exe PRIVATE simulation::utils)

add_subdirectory(scripts)

# Default run settings
#==============================================================================#
add_custom_target(run
    COMMAND ${CMAKE_BINARY_DIR}/Simulation.exe
    DEPENDS Simulation.exe
    WORKING_DIRECTORY ${CMAKE_BINARY_DIR}
)

# Used to build the documentation, not really necessary
#==============================================================================#
find_package(Doxygen QUIET)
if(DOXYGEN_FOUND)
    message(STATUS "Doxygen found")
    
    set(DOXYGEN_INPUT_DIR "${CMAKE_SOURCE_DIR}/src")
    set(DOXYGEN_OUTPUT_DIR "${CMAKE_BINARY_DIR}/docs")

    # Configure the Doxyfile with real paths
    configure_file(
        ${CMAKE_SOURCE_DIR}/doc/Doxyfile.in 
        ${CMAKE_BINARY_DIR}/Doxyfile 
        @ONLY
    )

    add_custom_target(doc
        COMMAND ${DOXYGEN_EXECUTABLE} ${CMAKE_BINARY_DIR}/Doxyfile 
        WORKING_DIRECTORY ${CMAKE_SOURCE_DIR}/doc
        COMMENT "Generating doc with Doxygen"
        VERBATIM
    )
else ()
    message(STATUS "Doxygen not found on the system, doc target not available")
endif()

# Optional code formatting with fprettify
#==============================================================================#
find_program(FPRETTIFY_EXECUTABLE fprettify)
if(FPRETTIFY_EXECUTABLE)
    message(STATUS "fprettify found")
    file(GLOB FPRETTIFY_SOURCES CONFIGURE_DEPENDS ${CMAKE_SOURCE_DIR}/src/*.f90)

    add_custom_target(fmt
        COMMAND ${FPRETTIFY_EXECUTABLE} --config-search ${FPRETTIFY_SOURCES}
        WORKING_DIRECTORY ${CMAKE_SOURCE_DIR}
        COMMENT "Formatting Fortran sources with fprettify"
        VERBATIM
    )
else ()
    message(STATUS "fprettify not found on the system, fmt target not available")
endif()
