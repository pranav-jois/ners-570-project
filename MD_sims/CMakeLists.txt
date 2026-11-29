message(STATUS "Processing MD_sims library...")
add_subdirectory(include)
add_subdirectory(src)

message(STATUS "Processing MD_sims executable...")
add_subdirectory(app)

message(STATUS "Processing MD_sims unit tests...")
add_subdirectory(tests)
