// Regenerates the small example trajectories used by visualize_unit_test.py:
//   xyz/traj.xyz   gsd/traj.gsd   lammps/traj.lammpstrj (+ traj.thermo)
//
// Build and run (writes into this folder of the source tree):
//   cmake --build build --target make_visualize_fixtures
//   ./build/MD_sims/tests/make_visualize_fixtures MD_sims/tests/data/visualize
//
// Only needed if the output formats change. The values the test relies on
// are listed in README.txt next to this file; keep them in sync.
//
// Configuration: 64 particles on an 8 x 8 grid (spacing 1.25) in a 10 x 10
// box, each jittered by up to +-0.15, so some neighbours overlap (WCA forces
// and energies are non-zero but moderate). Random bearings. Active force
// F_a = 2 (Pe = 20, D_r = 0.1, gamma = 1, sigma = 1). Three frames at steps
// 0, 100, 200 (dt = 0.002); between frames each particle takes a short step
// along its bearing plus a little noise and turns a little, so the frames
// differ without any pair overlapping badly.
#include <algorithm>
#include <cmath>
#include <iostream>
#include <random>
#include <string>

#include "box.hpp"
#include "cell_list.hpp"
#include "forces.hpp"
#include "trajectory_writer.hpp"
#include "wca.hpp"

int main(int argc, char** argv) {
    if (argc != 2) {
        std::cerr << "usage: make_visualize_fixtures <output folder>\n";
        return 1;
    }
    const int side = 8;
    const int N = side * side;
    const double L = 10.0;
    const double spacing = L / side;
    const double fa = 2.0, gamma = 1.0, dt = 0.002;
    const int steps_per_frame = 100;

    md::Box box(L, L);
    md::ParticleData p;
    p.resize(N);

    std::mt19937 rng(570);
    std::uniform_real_distribution<double> jitter(-0.15, 0.15);
    std::uniform_real_distribution<double> angle(-M_PI, M_PI);
    std::normal_distribution<double> turn(0.0, 0.3);
    for (int i = 0; i < N; i++) {
        double x = -L / 2 + (i % side + 0.5) * spacing + jitter(rng);
        double y = -L / 2 + (i / side + 0.5) * spacing + jitter(rng);
        box.wrap(x, y);
        p.x[i] = x;
        p.y[i] = y;
        p.theta[i] = angle(rng);
        p.tag[i] = i;
    }

    md::WriterOptions o;
    o.output_dir = argv[1];
    o.name = "traj";
    o.dt = dt;
    md::TrajectoryWriter w(o);
    md::CellList cells(L, L, md::wca_cutoff(1.0));

    for (int frame = 0; frame < 3; frame++) {
        if (frame > 0) {
            // stand-in dynamics, kept gentle so no pair overlaps badly: a
            // short step along the bearing plus a little noise, then a turn
            for (int i = 0; i < N; i++) {
                double x = p.x[i] + 0.05 * std::cos(p.theta[i]) + 0.1 * jitter(rng);
                double y = p.y[i] + 0.05 * std::sin(p.theta[i]) + 0.1 * jitter(rng);
                box.wrap(x, y);
                p.x[i] = x;
                p.y[i] = y;
                p.theta[i] = std::remainder(p.theta[i] + turn(rng), 2 * M_PI);
            }
        }
        // closest pair, printed so the fixture can be checked by eye
        double rmin = 1e9;
        for (int i = 0; i < N; i++) {
            for (int j = i + 1; j < N; j++) {
                double dx = p.x[i] - p.x[j], dy = p.y[i] - p.y[j];
                box.min_vector_pbc(dx, dy);
                rmin = std::min(rmin, std::hypot(dx, dy));
            }
        }
        std::cout << "frame " << frame << ": closest pair " << rmin << "\n";
        cells.build(p);
        md::forces_from_cell_list(p, box, cells, 1.0, 1.0);
        md::active_forces(p, fa);
        md::overdamped_velocities(p, gamma);
        for (md::TrajFormat f : {md::TrajFormat::xyz, md::TrajFormat::gsd,
                                 md::TrajFormat::lammps}) {
            w.write(p, box, frame * steps_per_frame, f);
        }
    }
    std::cout << "wrote fixtures to " << argv[1] << "\n";
    return 0;
}
