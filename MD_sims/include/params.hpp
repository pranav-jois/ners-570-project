#pragma once

#include <cmath>
#include <iosfwd>
#include <string>
#include <vector>

#include "traj_format.hpp"

namespace md {

struct SimParams {
    int N = 1000;                   // number of particles
    double rho = 0.5;               // area density N / L^2 (sets box size)
    double dt = 0.001;              // timestep
    int num_timesteps = 1000;       // number of timesteps
    double sigma = 1.0;             // wca sigma (particle diameter)
    double epsilon = 1.0;           // wca epsilon
    double Pe = 1.0;                // Peclet number (active force strength)
    double D_r = 1.0;               // rotational diffusion coefficient
    double gamma = 1.0;             // translational drag coefficient
    double mass = 1.0;              // particle mass (only used for momentum,
                                    // kinetic energy and moment of inertia;
                                    // the dynamics are overdamped)
    int output_freq = 1000;         // trajectory output frequency
    int print_freq = 5000;          // progress line every this many steps
                                    // (0 = no progress lines)
    unsigned long seed = 1;         // random number seed

    // Output: every format in output_formats is written to
    // <output_dir>/<format>/<output_name>.<ext>
    std::string output_dir = ".";
    std::string output_name = "traj";
    std::vector<TrajFormat> output_formats = {TrajFormat::xyz, TrajFormat::gsd,
                                              TrajFormat::lammps};

    // read "key = value" from file. '#' indicates comments (which can either
    // be on their own line or at the end of the line)
    static SimParams from_file(const std::string& path);

    // every parameter (and the derived box side and F_a), one per line
    void print(std::ostream& out) const;

    // side length of the square box that gives N particles at density rho
    double box_length() const {
        return std::sqrt(N / rho);
    }

    // Magnitude of the active force from the Peclet number.
    // Pe = v0 / (sigma * D_r) with swim speed v0 = F_a / gamma, so
    //     F_a = Pe * D_r * gamma * sigma.
    double active_force() const {
        return Pe * D_r * gamma * sigma;
    }
};

}  // namespace md
