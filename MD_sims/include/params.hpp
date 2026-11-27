#pragma once

#include <cstdint>
#include <string>

namespace md {

struct SimParams{
    int N = 1000;                   // number of particles
    double Lx = 10;                 // width of box
    double Ly = 10;                 // height of box
    double dt = 0.001;              // timestep
    int num_timesteps = 1000;       // number of timesteps
    double sigma = 1.0;             // wca sigma
    double epsilon = 1.0;           // wca epsilon

    // read "key = value" from file. '#' indicates comments (which can either
    // be on their own line or at the end of the line)
    static SimParams from_file(const std::string& path);
};

}  // namespace md
