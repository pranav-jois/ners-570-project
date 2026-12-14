# Micro-benchmarks: time individual functions of the MD_sims library.
# Run them with:   ctest -L benchmark -V
# Skip them with:  ctest -LE benchmark
# Build in Release for meaningful numbers: -DCMAKE_BUILD_TYPE=Release

set(MD_BENCHMARKS
  forces_bench
  integrate_bench
)

foreach(bench ${MD_BENCHMARKS})
  add_executable(${bench} ${bench}.cpp)
  target_link_libraries(${bench} PRIVATE MD_sims)
  add_test(NAME ${bench} COMMAND ${bench})
  set_tests_properties(${bench} PROPERTIES LABELS benchmark)
endforeach()
