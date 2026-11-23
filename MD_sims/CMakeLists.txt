message(STATUS "Processing MD_sims library...")
add_subdirectory(include)
add_subdirectory(src)

message(STATUS "Processing MD_sims unit tests...")
add_subdirectory(tests)
