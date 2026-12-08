cmake_minimum_required(VERSION 3.10)

project(MD_sims VERSION 0.1.0)

enable_language(CXX)
set(CMAKE_CXX_STANDARD 20)
set(CMAKE_CXX_STANDARD_REQUIRED True)

list(APPEND CMAKE_MODULE_PATH "${CMAKE_CURRENT_SOURCE_DIR}/cmake")

# Enable testing with CTest (needed for ctest to find any tests)
include(CTest)
enable_testing()

# To build with coverage testing run the following from root:
# cmake -S . -B build -DCMAKE_BUILD_TYPE=Debug -DENABLE_COVERAGE=True

# macOS users: lcov requires .gcno and .gcda files, not readable/written by Apple's gcov (binary is somewhere like /usr/bin/gcov)
# macOS users: tell lcov to use Homebrew gcc by passing e.g -DGCOV_TOOL=gcov-16

if(ENABLE_COVERAGE)
    set(GCOV_TOOL gcov CACHE STRING "gcov matching the compiler")
    # set compiler flags
    string(APPEND CMAKE_CXX_FLAGS " -O0 -coverage")

    # find required tools
    find_program(LCOV lcov REQUIRED)
    find_program(GENHTML genhtml REQUIRED)

    # add coverage target
    add_custom_target(coverage
        # first run the tests so test executables ecist
        COMMAND ${CMAKE_CTEST_COMMAND} --test-dir ${CMAKE_BINARY_DIR} --output-on-failure
        # gather data
        COMMAND ${LCOV} --directory . --capture --output-file coverage.info --gcov-tool ${GCOV_TOOL}
        # generate report
        COMMAND ${GENHTML} --demangle-cpp -o coverage coverage.info
        WORKING_DIRECTORY ${CMAKE_BINARY_DIR}
    )
    
endif()

add_subdirectory(MD_sims)

if(ENABLE_COVERAGE)
    get_property(TESTS GLOBAL PROPERTY MD_TEST_TARGETS)
    add_dependencies(coverage ${TESTS})
endif()
