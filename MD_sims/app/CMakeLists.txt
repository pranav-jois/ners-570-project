# The simulation executable: md_sim <parameter file>
add_executable(md_sim main.cpp)
target_link_libraries(md_sim PRIVATE MD_sims)

# Two-point correlation function of a finished run: md_tpcf <run dir>
add_executable(md_tpcf tpcf_main.cpp)
target_link_libraries(md_tpcf PRIVATE MD_sims)
