cmake_minimum_required(VERSION 3.22)
project(flash2opmd VERSION 0.1.0 LANGUAGES C CXX)

set(CMAKE_CXX_STANDARD 20)
set(CMAKE_CXX_STANDARD_REQUIRED ON)
if(NOT CMAKE_BUILD_TYPE)
    set(CMAKE_BUILD_TYPE Release)
endif()

find_package(MPI REQUIRED COMPONENTS C CXX)
find_package(HDF5 REQUIRED COMPONENTS C)
find_package(openPMD REQUIRED)

# the bbstage ADIOS2 build needs a newer libfabric than Intel MPI's copy
find_library(FABRIC_LIBRARY NAMES fabric)

add_executable(flash2opmd
    src/main.cpp
    src/flash_file.cpp)
target_include_directories(flash2opmd PRIVATE
    ${HDF5_INCLUDE_DIRS} third_party)
target_compile_definitions(flash2opmd PRIVATE ${HDF5_DEFINITIONS})
target_link_libraries(flash2opmd PRIVATE
    MPI::MPI_CXX ${HDF5_C_LIBRARIES} openPMD::openPMD
    $<$<BOOL:${FABRIC_LIBRARY}>:${FABRIC_LIBRARY}>)

# bit-exactness gate: same stack as the converter (bbstage ADIOS2 BP5 is
# only reliably readable by readers built against a matching ADIOS2)
add_executable(flash2validate tests/validate.cpp)
target_link_libraries(flash2validate PRIVATE
    MPI::MPI_CXX ${HDF5_C_LIBRARIES} openPMD::openPMD
    $<$<BOOL:${FABRIC_LIBRARY}>:${FABRIC_LIBRARY}>)
