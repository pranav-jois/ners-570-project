# Build one test executable from a .cpp file, link it to MD_sims, and register it with CTest.
# Usage: MD_sims_add_test(./my_test.cpp)   ->  creates test "test_my_test"
macro(MD_sims_add_test FILENAME)
  get_filename_component(TESTNAME ${FILENAME} NAME_WE)
  set(TESTNAME "test_${TESTNAME}")

  add_executable(${TESTNAME} ${FILENAME})
  target_link_libraries(${TESTNAME} PRIVATE MD_sims)
  add_test(NAME ${TESTNAME} COMMAND ${TESTNAME})
  set_tests_properties(${TESTNAME} PROPERTIES
                       ENVIRONMENT OMP_NUM_THREADS=${MD_TEST_THREADS})
  set_property(GLOBAL APPEND PROPERTY MD_TEST_TARGETS ${TESTNAME})
endmacro()
