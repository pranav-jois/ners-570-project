# The simulation executable: md_sim <parameter file>
add_executable(md_sim main.cpp)
target_link_libraries(md_sim PRIVATE MD_sims)
