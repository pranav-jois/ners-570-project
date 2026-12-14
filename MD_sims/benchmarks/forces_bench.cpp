// Micro-benchmark: WCA force loop, naive O(N^2) vs cell list, plus the cell
// list rebuild. Run with: ctest -L benchmark -V  (build in Release)
#include <chrono>
#include <iostream>

#include "box.hpp"
#include "cell_list.hpp"
#include "forces.hpp"
#include "initialize.hpp"
#include "params.hpp"
#include "wca.hpp"

int main() {
    using clock = std::chrono::steady_clock;
    const int reps = 20;
    std::cout << "N naive_ms cell_ms build_ms\n";

    for (int N : {100, 200, 400, 800, 1600, 2500, 3200}) {
        md::SimParams params;
        params.N = N;
        const double L = params.box_length();
        md::Box box(L, L);
        md::ParticleData particles;
        particles.resize(N);
        md::initialize(particles, box, params);
        md::CellList cells(L, L, md::wca_cutoff(params.sigma));

        // one warm up call of each before timing
        cells.build(particles);
        md::forces_from_cell_list(particles, box, cells, params.sigma, params.epsilon);
        md::forces_naive(particles, box, params.sigma, params.epsilon);

        auto t0 = clock::now();
        for (int r = 0; r < reps; r++) cells.build(particles);
        auto t1 = clock::now();
        for (int r = 0; r < reps; r++)
            md::forces_from_cell_list(particles, box, cells, params.sigma, params.epsilon);
        auto t2 = clock::now();
        for (int r = 0; r < reps; r++)
            md::forces_naive(particles, box, params.sigma, params.epsilon);
        auto t3 = clock::now();

        auto ms = [&](auto a, auto b) {
            return std::chrono::duration<double, std::milli>(b - a).count() / reps;
        };
        // print one force so the compiler cannot skip the loops
        std::cout << N << " " << ms(t2, t3) << " " << ms(t1, t2) << " "
                  << ms(t0, t1) << "  (check " << particles.fx_wca[0] << ")\n";
    }
}
