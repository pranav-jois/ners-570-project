// Basic sanity checks for the WCA potential. Returns non-zero on failure so CTest reports it.
#include <cmath>
#include <iostream>

#include "wca.hpp"

static int failures = 0;

static void check(bool ok, const char* what) {
  if (!ok) {
    std::cerr << "FAILED: " << what << "\n";
    ++failures;
  }
}

int main() {
  const double sigma = 1.0, eps = 1.0, tol = 1e-12;
  const double rc = md::wca_cutoff(sigma);

  check(std::abs(md::wca_potential(rc, sigma, eps)) < tol, "potential is zero at the cutoff");
  check(std::abs(md::wca_force(rc, sigma, eps)) < tol, "force is zero at the cutoff");
  check(md::wca_potential(1.5 * rc, sigma, eps) == 0.0, "potential is zero beyond the cutoff");
  check(md::wca_force(1.5 * rc, sigma, eps) == 0.0, "force is zero beyond the cutoff");
  check(md::wca_force(0.9 * sigma, sigma, eps) > 0.0, "force is repulsive inside the cutoff");

  if (failures == 0) std::cout << "All WCA tests passed.\n";
  return failures == 0 ? 0 : 1;
}
