#include "box.hpp"
#include <cmath>

namespace md {

namespace {

void wrap_coord(double& x, double L)  {
    double mult;

    // Measures distance from zero-centered box as a multiple of L.
    mult = std::floor((x + 0.5*L) / L);
    x -= L * mult;

    // Safeguard against roundoff error.
    if (x >= 0.5 * L) {
        x -= L;
    } else if (x < -0.5 * L) {
        x += L;
    }
}

}  // namespace

void Box::wrap(double& x, double& y) const {
    wrap_coord(x, Lx);
    wrap_coord(y, Ly);
}

void Box::min_vector_pbc(double& dx, double& dy) const {
    dx -= Lx * std::round(dx / Lx);
    dy -= Ly * std::round(dy / Ly);
}

}  // namespace md
