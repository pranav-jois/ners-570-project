#pragma once

#include <cmath>
#include <string>

namespace md {

struct SimParams {
    int N = 1000;                   // number of particles
    double rho = 0.5;               // area density N / L^2 (sets box size)
    double dt = 0.001;              // timestep
    int num_timesteps = 1000;       // number of timesteps
    double sigma = 1.0;             // wca sigma
    double epsilon = 1.0;           // wca epsilon
	double Pe = 1.0;								// Peclet number (active force strength)
    int output_freq = 1000;         // trajectory output frequency
	unsigned long seed = 1;         // random number seed
    std::string output_file = "traj.lammpstrj";  // trajectory output file

    // read "key = value" from file. '#' indicates comments (which can either
    // be on their own line or at the end of the line)
    static SimParams from_file(const std::string& path);

    // side length of the square box that gives N particles at density rho
    double box_length() const {
        return std::sqrt(N / rho);
    }
};

}  // namespace md
