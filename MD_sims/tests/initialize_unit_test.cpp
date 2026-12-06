// Sanity check for initialize.cpp

#include <algorithm>
#include <cmath>
#include <iostream>
#include <set>
#include <string>

#include "box.hpp"
#include "initialize.hpp"
#include "params.hpp"
#include "particles.hpp"

static int failures = 0;

static void check(bool ok, const std::string& what) {
    if (!ok) {
        std::cerr << "FAILED: " << what << "\n";
        ++failures;
    }
}

static void check_initialize(int N, double Lx, double Ly,
                             const std::string& name) {
    md::SimParams params;
    params.N = N;
    const md::Box box(Lx, Ly);

    md::ParticleData p;
    md::initialize(p, box, params);

    // check right number of particles, unique tags
    check(p.N == N && static_cast<int>(p.x.size()) == N &&
              static_cast<int>(p.theta.size()) == N,
          name + ": N particles");
    const std::set<int> tags(p.tag.begin(), p.tag.end());
    check(static_cast<int>(tags.size()) == N, name + ": tags are unique");

    // check all  inside the box, with a buffer from the walls
    const double buffer = 0.5 * params.sigma;
    double closest_wall = 1e300;
    for (int i = 0; i < p.N; i++) {
        closest_wall = std::min({closest_wall,
                                 p.x[i] + Lx / 2, Lx / 2 - p.x[i],
                                 p.y[i] + Ly / 2, Ly / 2 - p.y[i]});
    }
    check(closest_wall >= buffer,
          name + ": every particle at least sigma/2 from the walls "
                 "(closest " + std::to_string(closest_wall) + ")");

    // check no overlaps, using minimum boundaries with PBCs
    double closest_pair = 1e300;
    for (int i = 0; i < p.N; i++) {
        for (int j = i + 1; j < p.N; j++) {
            double dx = p.x[i] - p.x[j];
            double dy = p.y[i] - p.y[j];
            box.min_vector_pbc(dx, dy);
            closest_pair = std::min(closest_pair, std::hypot(dx, dy));
        }
    }
    check(closest_pair >= params.sigma,
          name + ": no two particles closer than sigma "
                 "(closest " + std::to_string(closest_pair) + ")");

    // random angles: not all the same, and on average no preferred direction.
    // For N random angles the mean of cos and sin is ~ 1/sqrt(2N), so allow
    // 5/sqrt(N) (to check distribution for larger N).
    bool all_same = true;
    double sum_cos = 0.0, sum_sin = 0.0;
    for (int i = 0; i < p.N; i++) {
        all_same = all_same && p.theta[i] == p.theta[0];
        sum_cos += std::cos(p.theta[i]);
        sum_sin += std::sin(p.theta[i]);
    }
    if (N > 1) {
        check(!all_same, name + ": angles are not all the same");
    }
    if (N >= 1000) {
        const double tol = 5.0 / std::sqrt(N);
        check(std::abs(sum_cos / N) < tol && std::abs(sum_sin / N) < tol,
              name + ": angles have no preferred direction");
    }
}

int main() {
    check_initialize(100, 20.0, 20.0, "square box, N = 100");
    check_initialize(101, 20.0, 20.0, "N not a perfect square");
    check_initialize(100, 20.0, 12.0, "rectangular box");
    // box built from rho exactly the way Simulation does it
    md::SimParams ref;
    ref.N = 2500;
    ref.rho = 0.55;
    check_initialize(ref.N, ref.box_length(), ref.box_length(),
                     "reference case, rho = 0.55");

    if (failures == 0) std::cout << "All initialize tests passed.\n";
    return failures == 0 ? 0 : 1;
}
