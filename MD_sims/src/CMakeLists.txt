# Create a CMake variable listing all the source files
file(GLOB MD_SOURCES ${CMAKE_CURRENT_SOURCE_DIR}/*.cpp)

# Define the software library MD_sims (lib_MD_sims.a)
add_library(MD_sims ${MD_SOURCES})

# Define include dirs for library
target_include_directories(MD_sims PUBLIC ${MD_INCLUDE_DIR})

#Save variable as a global variable (that's what CACHE means) for later use
set(MD_LIB_DIR "${CMAKE_CURRENT_SOURCE_DIR}" CACHE STRING "Include directory for linking MD_sims library")

find_package(OpenMP REQUIRED COMPONENTS CXX)

target_link_libraries(MD_sims
    PUBLIC
        OpenMP::OpenMP_CXX
)
