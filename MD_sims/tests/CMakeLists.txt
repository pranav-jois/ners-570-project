include(MD_sims_add_test)

MD_sims_add_test(./wca_unit_test.cpp)
MD_sims_add_test(./params_unit_test.cpp)
MD_sims_add_test(./box_unit_test.cpp)
MD_sims_add_test(./cell_list_unit_test.cpp)
MD_sims_add_test(./forces_unit_test.cpp)
MD_sims_add_test(./trajectory_writer_unit_test.cpp)
MD_sims_add_test(./simulation_unit_test.cpp)
MD_sims_add_test(./initialize_unit_test.cpp)
MD_sims_add_test(./output_formats_unit_test.cpp)
MD_sims_add_test(./free_particle_msd_unit_test.cpp)
MD_sims_add_test(./tpcf_unit_test.cpp)

# Regenerates the example trajectories in data/visualize/ (not built by
# default; see data/visualize/README.txt)
add_executable(make_visualize_fixtures EXCLUDE_FROM_ALL
               ./data/visualize/make_fixtures.cpp)
target_link_libraries(make_visualize_fixtures PRIVATE MD_sims)

# Python visualization tool (tools/render_frame.py): only when python3 with
# numpy and matplotlib is available, so the C++ tests never depend on it.
find_package(Python3 COMPONENTS Interpreter)
if(Python3_FOUND)
  execute_process(
    COMMAND ${Python3_EXECUTABLE} -c "import numpy, matplotlib"
    RESULT_VARIABLE MD_VIZ_IMPORT_FAILED OUTPUT_QUIET ERROR_QUIET)
  if(MD_VIZ_IMPORT_FAILED EQUAL 0)
    add_test(NAME test_render_frame
             COMMAND ${Python3_EXECUTABLE}
                     ${PROJECT_SOURCE_DIR}/tools/test_render_frame.py
                     $<TARGET_FILE:md_sim>)
    # PNGs from the example xyz / gsd / lammpstrj files in data/visualize/
    add_test(NAME test_visualize_unit_test
             COMMAND ${Python3_EXECUTABLE}
                     ${CMAKE_CURRENT_SOURCE_DIR}/visualize_unit_test.py)
    # Free-particle MSD from md_sim's GSD output vs the exact result
    # (tools/free_particle_msd.py; the C++ test above checks the integrator
    # itself), and the same with HOOMD-blue: md_sim vs HOOMD vs exact.
    # The HOOMD test is reported as skipped when hoomd is not installed.
    add_test(NAME test_free_particle_msd
             COMMAND ${Python3_EXECUTABLE}
                     ${PROJECT_SOURCE_DIR}/tools/free_particle_msd.py
                     $<TARGET_FILE:md_sim>)
    add_test(NAME test_free_particle_msd_hoomd
             COMMAND ${Python3_EXECUTABLE}
                     ${PROJECT_SOURCE_DIR}/tools/free_particle_msd.py
                     $<TARGET_FILE:md_sim> --hoomd)
    set_tests_properties(test_free_particle_msd_hoomd
                         PROPERTIES SKIP_RETURN_CODE 77)
    set_tests_properties(test_render_frame test_visualize_unit_test
                         test_free_particle_msd test_free_particle_msd_hoomd
                         PROPERTIES ENVIRONMENT OMP_NUM_THREADS=${MD_TEST_THREADS})
  else()
    message(STATUS "numpy/matplotlib not found: skipping test_render_frame, "
                   "test_visualize_unit_test and the free-particle MSD tests")
  endif()
else()
  message(STATUS "python3 not found: skipping test_render_frame and "
                 "test_visualize_unit_test")
endif()
