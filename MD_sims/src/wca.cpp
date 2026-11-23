#include "wca.hpp"

#include <cmath>

namespace md {

double wca_cutoff(double sigma) { return std::pow(2.0, 1.0 / 6.0) * sigma; }

double wca_potential(double r, double sigma, double epsilon) {
  if (r > wca_cutoff(sigma)) return 0.0;
  const double sr6 = std::pow(sigma / r, 6);
  return 4.0 * epsilon * (sr6 * sr6 - sr6) + epsilon;
}

double wca_force(double r, double sigma, double epsilon) {
  if (r > wca_cutoff(sigma)) return 0.0;
  const double sr6 = std::pow(sigma / r, 6);
  return 24.0 * epsilon / r * (2.0 * sr6 * sr6 - sr6);
}

}  // namespace md
