#pragma once

// Weeks-Chandler-Andersen (WCA) pair interaction.
// Purely repulsive; zero for r > 2^(1/6) * sigma.
namespace md {

// Cutoff distance r_c = 2^(1/6) * sigma
double wca_cutoff(double sigma);

// Potential energy U_WCA(r)
double wca_potential(double r, double sigma, double epsilon);

// Magnitude of the repulsive force, -dU/dr (positive = pushes particles apart)
double wca_force(double r, double sigma, double epsilon);

}  // namespace md
