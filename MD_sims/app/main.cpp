// Run a simulation from a parameter file.
// Usage: md_sim <parameter file>

#include <exception>
#include <iostream>

#include "params.hpp"
#include "simulation.hpp"

int main(int argc, char** argv) {
    if (argc != 2) {
        std::cerr << "usage: " << argv[0] << " <parameter file>\n";
        return 1;
    }

    try {
        md::Simulation sim(md::SimParams::from_file(argv[1]));
        sim.run(&std::cout);   // parameters + progress to stdout
    } catch (const std::exception& e) {
        std::cerr << "error: " << e.what() << "\n";
        return 1;
    }

    return 0;
}
