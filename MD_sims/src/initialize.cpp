#include "initialize.hpp"

#include <algorithm>
#include <cmath>
#include <random>
#include <stdexcept>
#include <string>

namespace md {

/*
N particles on a rectangular grid that fills the box.
The box is set from the user-input density: L = sqrt(N / rho), so N / (Lx * Ly) = rho.
Give each particle a random fA angle theta in [-pi, pi).
Grid: nx cols by ny rows,so the spacing is the same in x and y (~ 1/sqrt(rho)).

Each particle sits at the center of its grid cell, so
  * every particle is half a spacing (ax/2, ay/2) from the box edges, and
  * the gap across the periodic boundary is one full spacing, the same as
    between neighbours inside the box. The box edge is invisible.
If N does not fill the grid, the last (top) row is left partly empty.
*/


void initialize(ParticleData& particles, const Box& box,
                const SimParams& params) {
    const int N = params.N;
    if (N <= 0) {
        throw std::invalid_argument("initialize: N must be positive");
    }

    // grid dimensions: nx / ny ~ Lx / Ly and nx * ny >= N
    int nx = static_cast<int>(std::ceil(std::sqrt(N * box.Lx / box.Ly)));
    if (nx > N) nx = N;
    const int ny = (N + nx - 1) / nx;   // ceil(N / nx)

    const double ax = box.Lx / nx;      // grid spacing in x
    const double ay = box.Ly / ny;      // grid spacing in y

	// ensure physically allowable density from user inputs
    if (std::min(ax, ay) < params.sigma) {
        throw std::invalid_argument(
            "initialize: density " + std::to_string(N / box.area()) +
            " is too high for a non-overlapping grid (spacing " +
            std::to_string(std::min(ax, ay)) + " < sigma = " +
            std::to_string(params.sigma) + ")");
    }

    // edge buffer: half a grid spacing from each wall
    const double x0 = -0.5 * box.Lx + 0.5 * ax;
    const double y0 = -0.5 * box.Ly + 0.5 * ay;

    std::mt19937_64 rng(params.seed);
    const double pi = std::acos(-1.0);
    std::uniform_real_distribution<double> random_angle(-pi, pi);

    // set all initial forces and velocities to zero
    particles = ParticleData();
    particles.resize(N);

    for (int i = 0; i < N; i++) {
        const int col = i % nx;
        const int row = i / nx;
        particles.x[i] = x0 + col * ax;
        particles.y[i] = y0 + row * ay;
        particles.theta[i] = random_angle(rng);
        particles.tag[i] = i;
    }
}

}  // namespace md
