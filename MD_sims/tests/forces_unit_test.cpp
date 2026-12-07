// Unit tests for forces_naive and forces_from_cell_list. Returns non-zero on
// failure so CTest reports it.
#include <algorithm>
#include <cmath>
#include <iostream>
#include <random>
#include <string>
#include <vector>

#include "box.hpp"
#include "cell_list.hpp"
#include "forces.hpp"
#include "particles.hpp"
#include "wca.hpp"

static int failures = 0;

static void check(bool ok, const std::string& what) {
    if (!ok) {
        std::cerr << "FAILED: " << what << "\n";
        ++failures;
    }
}

static bool near(double a, double b, double rel_tol = 1e-12) {
    return std::abs(a - b) <= rel_tol * std::max(1.0, std::abs(b));
}

// Two particles a distance r apart along x: equal and opposite forces of
// size wca_force(r), each pushing away from the other.
static void test_two_particles() {
    md::Box box(10.0, 10.0);
    const double r = 1.05;
    const double expected = md::wca_force(r, 1.0, 1.0);

    md::ParticleData p;
    p.resize(2);
    p.x = {0.0, r};
    p.y = {0.0, 0.0};

    md::forces_naive(p, box, 1.0, 1.0);
    check(near(p.fx_wca[0], -expected) && near(p.fx_wca[1], expected),
          "two particles: naive forces are equal, opposite, and repulsive");
    check(p.fy_wca[0] == 0.0 && p.fy_wca[1] == 0.0,
          "two particles: naive forces have no y component");

    md::CellList cells(10.0, 10.0, md::wca_cutoff(1.0));
    cells.build(p);
    md::forces_from_cell_list(p, box, cells, 1.0, 1.0);
    check(near(p.fx_wca[0], -expected) && near(p.fx_wca[1], expected),
          "two particles: cell-list forces are equal, opposite, and repulsive");
}

// Particles at x = -4.9 and x = 4.8 in a box of 10 are 0.3 apart through
// the wall: particle 0 is pushed right (+x), particle 1 is pushed left.
static void test_across_wall() {
    md::Box box(10.0, 10.0);
    const double expected = md::wca_force(0.3, 1.0, 1.0);

    md::ParticleData p;
    p.resize(2);
    p.x = {-4.9, 4.8};
    p.y = {0.0, 0.0};

    md::forces_naive(p, box, 1.0, 1.0);
    check(near(p.fx_wca[0], expected) && near(p.fx_wca[1], -expected),
          "across wall: naive forces act through the periodic boundary");

    md::CellList cells(10.0, 10.0, md::wca_cutoff(1.0));
    cells.build(p);
    md::forces_from_cell_list(p, box, cells, 1.0, 1.0);
    check(near(p.fx_wca[0], expected) && near(p.fx_wca[1], -expected),
          "across wall: cell-list forces act through the periodic boundary");
}

// Particles just beyond the cutoff feel no force.
static void test_beyond_cutoff() {
    md::Box box(10.0, 10.0);
    const double r = md::wca_cutoff(1.0) * 1.001;

    md::ParticleData p;
    p.resize(2);
    p.x = {0.0, r};
    p.y = {0.0, 0.0};

    md::forces_naive(p, box, 1.0, 1.0);
    check(p.fx_wca[0] == 0.0 && p.fx_wca[1] == 0.0,
          "beyond cutoff: naive force is zero");

    md::CellList cells(10.0, 10.0, md::wca_cutoff(1.0));
    cells.build(p);
    md::forces_from_cell_list(p, box, cells, 1.0, 1.0);
    check(p.fx_wca[0] == 0.0 && p.fx_wca[1] == 0.0,
          "beyond cutoff: cell-list force is zero");
}

// Jittered lattice: most particles interact, including across the walls,
// but none overlap badly enough for forces to blow up.
static void jittered_lattice(md::ParticleData& p, const md::Box& box,
                             double spacing, std::mt19937& gen) {
    std::uniform_real_distribution<double> jitter(-0.3 * spacing / 1.2,
                                                  0.3 * spacing / 1.2);
    const int nx = static_cast<int>(box.Lx / spacing);
    const int ny = static_cast<int>(box.Ly / spacing);
    p.resize(nx * ny);
    for (int i = 0; i < p.N; i++) {
        p.x[i] = -0.5 * box.Lx + (i % nx + 0.5) * spacing + jitter(gen);
        p.y[i] = -0.5 * box.Ly + (i / nx + 0.5) * spacing + jitter(gen);
        box.wrap(p.x[i], p.y[i]);
    }
}

// The cell-list forces must match the naive forces (to roundoff), and all
// forces must add up to zero (Newton's third law). Rebuilt several times,
// as in a real run.
static void compare(double Lx, double Ly, double sigma, double epsilon,
                    unsigned seed, const std::string& label) {
    md::Box box(Lx, Ly);
    md::CellList cells(Lx, Ly, md::wca_cutoff(sigma));
    std::mt19937 gen(seed);
    md::ParticleData p;

    for (int build = 1; build <= 3; build++) {
        jittered_lattice(p, box, 1.2 * sigma, gen);
        const std::string name = label + " (build " + std::to_string(build) +
                                 "): ";

        md::forces_naive(p, box, sigma, epsilon);
        const std::vector<double> fx_ref = p.fx_wca, fy_ref = p.fy_wca;

        cells.build(p);
        md::forces_from_cell_list(p, box, cells, sigma, epsilon);

        double max_err = 0.0, max_f = 0.0, sum_fx = 0.0, sum_fy = 0.0;
        int interacting = 0;
        for (int i = 0; i < p.N; i++) {
            max_err = std::max({max_err, std::abs(p.fx_wca[i] - fx_ref[i]),
                                std::abs(p.fy_wca[i] - fy_ref[i])});
            max_f = std::max({max_f, std::abs(fx_ref[i]),
                              std::abs(fy_ref[i])});
            sum_fx += p.fx_wca[i];
            sum_fy += p.fy_wca[i];
            if (fx_ref[i] != 0.0 || fy_ref[i] != 0.0) {
                interacting++;
            }
        }

        check(interacting > p.N / 2,
              name + "test setup: most particles interact");
        check(max_err <= 1e-12 * max_f,
              name + "cell list matches naive (max error " +
                  std::to_string(max_err) + ")");
        check(std::abs(sum_fx) + std::abs(sum_fy) <= 1e-9 * max_f,
              name + "total force is zero");
    }
}

int main() {
    test_two_particles();
    test_across_wall();
    test_beyond_cutoff();
    compare(12.0, 12.0, 1.0, 1.0, 1, "square box");
    compare(15.6, 8.4, 1.0, 1.0, 2, "rectangular box");
    compare(4.8, 4.8, 1.0, 1.0, 3, "smallest box (3 x 3 cells)");
    compare(24.0, 24.0, 2.0, 0.5, 4, "sigma = 2, epsilon = 0.5");

    if (failures == 0) std::cout << "All force tests passed.\n";
    return failures == 0 ? 0 : 1;
}
