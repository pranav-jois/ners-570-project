// Micro-benchmark: the rest of a timestep (active forces, overdamped
// velocities, Euler-Maruyama update) and one full step as Simulation::run
// does it. Run with: ctest -L benchmark -V  (build in Release)
#include <chrono>
#include <iostream>
#include <random>

#include "box.hpp"
#include "cell_list.hpp"
#include "forces.hpp"
#include "initialize.hpp"
#include "integrate.hpp"
#include "params.hpp"
#include "wca.hpp"

int main() {
    using clock = std::chrono::steady_clock;
    const int reps = 20;
    std::cout << "N active_ms velocity_ms evolve_ms step_ms\n";

    for (int N : {100, 200, 400, 800, 1600, 2500, 3200}) {
        md::SimParams params;
        params.N = N;
        const double L = params.box_length();
        md::Box box(L, L);
        md::ParticleData particles;
        particles.resize(N);
        md::initialize(particles, box, params);
        md::CellList cells(L, L, md::wca_cutoff(params.sigma));
        std::mt19937_64 rng(params.seed);

        // one full step, same order as Simulation::run
        auto full_step = [&] {
            md::evolve_particles(particles, box, params, rng);
            cells.build(particles);
            md::forces_from_cell_list(particles, box, cells, params.sigma, params.epsilon);
            md::active_forces(particles, params.active_force());
            md::overdamped_velocities(particles, params.gamma);
        };

        // one warm up step before timing (also fills in the forces)
        full_step();

        auto t0 = clock::now();
        for (int r = 0; r < reps; r++) md::active_forces(particles, params.active_force());
        auto t1 = clock::now();
        for (int r = 0; r < reps; r++) md::overdamped_velocities(particles, params.gamma);
        auto t2 = clock::now();
        for (int r = 0; r < reps; r++) md::evolve_particles(particles, box, params, rng);
        auto t3 = clock::now();
        for (int r = 0; r < reps; r++) full_step();
        auto t4 = clock::now();

        auto ms = [&](auto a, auto b) {
            return std::chrono::duration<double, std::milli>(b - a).count() / reps;
        };
        // print one position so the compiler cannot skip the loops
        std::cout << N << " " << ms(t0, t1) << " " << ms(t1, t2) << " "
                  << ms(t2, t3) << " " << ms(t3, t4)
                  << "  (check " << particles.x[0] << ")\n";
    }
}
