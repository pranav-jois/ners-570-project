// Basic sanity checks for the WCA potential. Returns non-zero on failure so CTest reports it.
#include <cmath>
#include <iostream>
#include <algorithm>

#include "box.hpp"
#include "forces.hpp"
#include "particles.hpp"
#include "wca.hpp"

static int failures = 0;

// error checks
static void check(bool ok, const char* what) {
  if (!ok) {
    std::cerr << "FAILED: " << what << "\n";
    ++failures;
  }
}

// Test N3L for one pair of particles
// The pair is placed along a diagonal so both components are tested.
static void test_newtons_third_law(double sigma, double eps) {
  md::Box box(10.0, 10.0);
  md::ParticleData p;
  p.resize(2);
  p.x = {0.10, 0.80};
  p.y = {0.20, -0.25};  // r ~  0.83 sigma, inside the cutoff

  md::forces_naive(p, box, sigma, eps);

  const double dx = p.x[0] - p.x[1], dy = p.y[0] - p.y[1];
  const double r = std::sqrt(dx * dx + dy * dy);
  const double F = md::wca_force(r, sigma, eps);
  const double tol = 1e-12 * std::max(1.0, F);

  check(F > 0.0, "third law: test pair is inside the cutoff");
  check(std::abs(p.fx_wca[0] + p.fx_wca[1]) <= tol && std::abs(p.fy_wca[0] + p.fy_wca[1]) <= tol,
        "third law: F_01 = -F_10");
  check(std::abs(std::hypot(p.fx_wca[0], p.fy_wca[0]) - F) <= tol,
        "third law: force magnitude equals wca_force(r)");
  // central force: F_01 parallel to r_01 (2D cross product ~ 0) and pointing away from particle 1 (repulsive)
  check(std::abs(dx * p.fy_wca[0] - dy * p.fx_wca[0]) <= tol * r,
        "third law: force acts along the line of centers");
  check(dx * p.fx_wca[0] + dy * p.fy_wca[0] > 0.0, "third law: force on particle 0 is repulsive");
}

// Test F = - dU/dr via minimal finite diff example
static void test_force_is_minus_gradient(double sigma, double eps) {
  const double rc = md::wca_cutoff(sigma);
  const double h = 1e-6 * sigma;
  const int n = 50;
  bool ok = true;

  for (int k = 0; k <= n; ++k) {
    // stop 2h short of the cutoff so the stencil never straddles it
    const double r = 0.9 * sigma + (rc - 2.0 * h - 0.9 * sigma) * k / n;
    const double dUdr = (md::wca_potential(r + h, sigma, eps) -
                         md::wca_potential(r - h, sigma, eps)) / (2.0 * h);
    const double F = md::wca_force(r, sigma, eps);
    if (std::abs(F + dUdr) > 1e-6 * std::max(1.0, std::abs(F))) {
      std::cerr << "  r = " << r << ": F = " << F << ", -dU/dr = " << -dUdr << "\n";
      ok = false;
    }
  }
  check(ok, "force equals -dU/dr (central finite difference)");
}


int main() {
  const double sigma = 1.0, eps = 1.0, tol = 1e-12;
  const double rc = md::wca_cutoff(sigma);

  check(std::abs(md::wca_potential(rc, sigma, eps)) < tol, "potential is zero at the cutoff");
  check(std::abs(md::wca_force(rc, sigma, eps)) < tol, "force is zero at the cutoff");
  check(md::wca_potential(1.5 * rc, sigma, eps) == 0.0, "potential is zero beyond the cutoff");
  check(md::wca_force(1.5 * rc, sigma, eps) == 0.0, "force is zero beyond the cutoff");
  check(md::wca_force(0.9 * sigma, sigma, eps) > 0.0, "force is repulsive inside the particle");

  test_force_is_minus_gradient(sigma, eps);
  test_force_is_minus_gradient(2.0, 0.5);  // non-unit parameters
  test_newtons_third_law(sigma, eps);

  if (failures == 0) std::cout << "All WCA tests passed.\n";
  return failures == 0 ? 0 : 1;
}
