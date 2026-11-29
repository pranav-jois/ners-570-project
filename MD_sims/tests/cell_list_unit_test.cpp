// Basic unit tests for md::CellList. Returns non-zero on failure so CTest
// reports it.
#include <iostream>
#include <random>
#include <stdexcept>
#include <string>
#include <vector>

#include "cell_list.hpp"
#include "particles.hpp"

static int failures = 0;

static void check(bool ok, const std::string& what) {
    if (!ok) {
        std::cerr << "FAILED: " << what << "\n";
        ++failures;
    }
}

// Grid size comes from floor(L / cutoff); boxes under 3 cells wide are
// rejected.
static void test_setup() {
    const md::CellList cells(10.0, 6.0, 1.0);
    check(cells.nx == 10 && cells.ny == 6, "setup: nx = 10, ny = 6");

    bool threw = false;
    try {
        md::CellList too_small(2.5, 10.0, 1.0);
    } catch (const std::invalid_argument&) {
        threw = true;
    }
    check(threw, "setup: a box under 3 cells wide throws");
}

// A few particles placed by hand, so the expected cells can be worked out
// on paper. Box 10 x 10, cutoff 2.5: a 4 x 4 grid of cells 2.5 wide.
// Cell index = cx + 4 * cy.
static void test_known_cells() {
    md::ParticleData p;
    p.resize(5);
    p.x = {-4.0, 4.0, -4.0, 0.0, 1.0};
    p.y = {-4.0, -4.0, 4.0, 0.0, 1.0};
    // particle 0: cx 0, cy 0 -> cell 0
    // particle 1: cx 3, cy 0 -> cell 3
    // particle 2: cx 0, cy 3 -> cell 12
    // particles 3 and 4: cx 2, cy 2 -> cell 10

    md::CellList cells(10.0, 10.0, 2.5);
    cells.build(p);

    auto count = [&](int c) {
        return cells.pointers[c + 1] - cells.pointers[c];
    };
    check(count(0) == 1, "known cells: cell 0 has 1 particle");
    check(count(3) == 1, "known cells: cell 3 has 1 particle");
    check(count(12) == 1, "known cells: cell 12 has 1 particle");
    check(count(10) == 2, "known cells: cell 10 has 2 particles");
    check(cells.pointers[16] == 5, "known cells: last pointer equals N");

    const int start = cells.pointers[10];
    check(cells.indices[start] == 3 && cells.indices[start + 1] == 4,
          "known cells: cell 10 lists particles 3 and 4");
}

// Random particles, rebuilt several times (as in a real run): every
// particle must be listed exactly once, in the cell matching its position.
static void test_random_rebuilds() {
    const double Lx = 20.0, Ly = 12.0;
    md::CellList cells(Lx, Ly, 1.1225);
    const int n_cells = cells.nx * cells.ny;

    md::ParticleData p;
    p.resize(500);
    std::mt19937 gen(1);
    std::uniform_real_distribution<double> ux(-0.5 * Lx, 0.5 * Lx);
    std::uniform_real_distribution<double> uy(-0.5 * Ly, 0.5 * Ly);

    for (int build = 1; build <= 3; ++build) {
        for (int i = 0; i < p.N; ++i) {
            p.x[i] = ux(gen);
            p.y[i] = uy(gen);
        }
        cells.build(p);

        const std::string label = "rebuild " + std::to_string(build) + ": ";
        check(cells.pointers[n_cells] == p.N, label + "last pointer equals N");
        if (cells.pointers[n_cells] != p.N) {
            continue;  // the loops below would index out of range
        }

        std::vector<int> times_listed(p.N, 0);
        int in_wrong_cell = 0;
        for (int c = 0; c < n_cells; ++c) {
            for (int k = cells.pointers[c]; k < cells.pointers[c + 1]; ++k) {
                const int i = cells.indices[k];
                ++times_listed[i];
                const int cx =
                    static_cast<int>((p.x[i] + 0.5 * Lx) * cells.nx / Lx);
                const int cy =
                    static_cast<int>((p.y[i] + 0.5 * Ly) * cells.ny / Ly);
                if (cx + cells.nx * cy != c) {
                    ++in_wrong_cell;
                }
            }
        }

        int not_once = 0;
        for (int t : times_listed) {
            if (t != 1) {
                ++not_once;
            }
        }
        check(not_once == 0, label + std::to_string(not_once) +
                                 " particles not listed exactly once");
        check(in_wrong_cell == 0, label + std::to_string(in_wrong_cell) +
                                      " particles in the wrong cell");
    }
}

int main() {
    test_setup();
    test_known_cells();
    test_random_rebuilds();

    if (failures == 0) std::cout << "All cell list tests passed.\n";
    return failures == 0 ? 0 : 1;
}
