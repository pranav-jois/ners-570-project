cmake_minimum_required(VERSION 3.10)

project(MD_sims VERSION 0.1.0)

enable_language(CXX)
set(CMAKE_CXX_STANDARD 20)
set(CMAKE_CXX_STANDARD_REQUIRED True)

list(APPEND CMAKE_MODULE_PATH "${CMAKE_CURRENT_SOURCE_DIR}/cmake")

# Enable testing with CTest (needed for ctest to find any tests)
include(CTest)
enable_testing()

# OpenMP threads for each test. Unset, OpenMP starts one thread per core (72 on
# a Great Lakes login node, where you only get 2 CPUs) and the tests crawl.
set(MD_TEST_THREADS 2 CACHE STRING "OMP_NUM_THREADS used when running tests")

string(APPEND CMAKE_CXX_FLAGS " -Wall -Wextra")

# To build with coverage testing run the following from root:
# cmake -S . -B build_cov -DCMAKE_BUILD_TYPE=Debug -DENABLE_COVERAGE=True

# lcov (>= 2.2) and genhtml come from the ners_project conda env (see environment.yml)
# all users: gcov must come from the same toolchain as the compiler; by default it is
# looked up next to the compiler, override with e.g. -DGCOV_TOOL=gcov-16
# macOS users: lcov requires .gcno and .gcda files, not readable/written by Apple's gcov (binary is somewhere like /usr/bin/gcov)

if(ENABLE_COVERAGE)
    # find the gcov that sits next to the compiler
    get_filename_component(COMPILER_DIR ${CMAKE_CXX_COMPILER} DIRECTORY)
    string(REGEX MATCH "^[0-9]+" COMPILER_MAJOR ${CMAKE_CXX_COMPILER_VERSION})
    find_program(GCOV_TOOL NAMES gcov-${COMPILER_MAJOR} gcov HINTS ${COMPILER_DIR} NO_DEFAULT_PATH REQUIRED)
    message(STATUS "Coverage: using gcov ${GCOV_TOOL}")
    # set compiler flags
    string(APPEND CMAKE_CXX_FLAGS " -O0 -coverage -fprofile-update=atomic -fcondition-coverage")

    # find required tools
    find_program(LCOV lcov REQUIRED)
    find_program(GENHTML genhtml REQUIRED)

    # add coverage target
    add_custom_target(coverage
        # first clean up old .gcda files
        COMMAND ${LCOV} --directory . --zerocounters
        # run the tests so test executables exist (benchmarks skipped: slow at -O0, no extra coverage)
        COMMAND ${CMAKE_CTEST_COMMAND} --test-dir ${CMAKE_BINARY_DIR} --output-on-failure -LE benchmark
        # gather data
        COMMAND ${LCOV} --directory . --capture --output-file coverage.info --branch-coverage --mcdc-coverage --gcov-tool ${GCOV_TOOL}
        # extract only what we want from coverage.info
        COMMAND ${LCOV} --extract coverage.info "*/MD_sims/src/*" "*/MD_sims/include/*" --output-file coverage.filtered.info --branch-coverage --mcdc-coverage
        COMMAND ${GENHTML} --demangle-cpp --branch-coverage --mcdc-coverage --function-coverage -o coverage coverage.filtered.info
        WORKING_DIRECTORY ${CMAKE_BINARY_DIR}
        VERBATIM
    )

endif()

add_subdirectory(MD_sims)

if(ENABLE_COVERAGE)
    get_property(TESTS GLOBAL PROPERTY MD_TEST_TARGETS)
    add_dependencies(coverage ${TESTS} md_sim)
endif()
