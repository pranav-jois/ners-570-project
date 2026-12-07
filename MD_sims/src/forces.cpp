#include "forces.hpp"
#include "wca.hpp"

#include <cmath>
#include <stdexcept>

namespace md {

// Neighbor list force summation
void forces_from_cell_list(ParticleData& particles, const Box& box,
                           const CellList& cells, double sigma,
                           double epsilon) {
    int nx = cells.nx;
    int ny = cells.ny;
    int i, j;                   // force pairs
    int idx, wcx, wcy, w_idx;   // temporary search variables
    double dx, dy, dist_sq, dist;
    double force;
    double fx_wca, fy_wca;      // WCA pair force sums (active force is separate)
    double energy, virial;      // per-particle energy and virial

    // compute cutoff
    double cutoff = wca_cutoff(sigma);

    // cells narrower than the cutoff would miss interacting pairs
    if (cells.cutoff < cutoff) {
        throw std::invalid_argument(
            "cell list cutoff is smaller than the WCA cutoff");
    }

    for (int cy = 0; cy < ny; cy++) {
        for (int cx = 0; cx < nx; cx++) {
            idx = cx + cy*nx;

            for (int k = cells.pointers[idx]; k < cells.pointers[idx+1]; k++) {
                // we will add forces to the particle at (x[i], y[i])
                i = cells.indices[k];
                fx_wca = 0;
                fy_wca = 0;
                energy = 0;
                virial = 0;

                // sum up force contributions from the eight surrounding boxes
                // and local box
                for (int nudge_x = -1; nudge_x < 2; nudge_x++) {
                    for (int nudge_y = -1; nudge_y < 2; nudge_y++) {

                        // wrapped indices -- written this way because the
                        // nudges can lead to negative indices
                        wcx = (cx + nudge_x + nx) % nx;
                        wcy = (cy + nudge_y + ny) % ny;
                        w_idx = wcx + wcy*nx;

                        for (int m = cells.pointers[w_idx];
                            m < cells.pointers[w_idx + 1]; m++) {
                            j = cells.indices[m];
                            if (j == i) {
                                continue;
                            }

                            dx = particles.x[i] - particles.x[j];
                            dy = particles.y[i] - particles.y[j];
                            box.min_vector_pbc(dx, dy);
                            dist_sq = dx*dx + dy*dy;

                            // cutoff check -- don't know if needed
                            if (dist_sq > cutoff*cutoff) {
                                continue;
                            }

                            dist = std::sqrt(dist_sq);
                            force = wca_force(dist, sigma, epsilon);

                            // get the force to be in the correct direction
                            fx_wca += force*dx / dist;
                            fy_wca += force*dy / dist;

                            // each particle of the pair gets half the pair
                            // energy and half of r_ij . F_ij = force*dist
                            energy += 0.5 * wca_potential(dist, sigma, epsilon);
                            virial += 0.5 * force * dist;
                        }
                    }
                }

                // finally populate the forces for our target particle
                particles.fx_wca[i] = fx_wca;
                particles.fy_wca[i] = fy_wca;
                particles.energy[i] = energy;
                particles.virial[i] = virial;
            }
        }
    }
}

// Naive O(N^2) force summation
void forces_naive(ParticleData& particles, const Box& box,
                  double sigma, double epsilon) {

    double fx_wca, fy_wca, energy, virial;
    double dx, dy, dist_sq, dist, cutoff, force;

    cutoff = wca_cutoff(sigma);

    for (int i = 0; i < particles.N; i++) {
        fx_wca = 0;
        fy_wca = 0;
        energy = 0;
        virial = 0;

        for (int j = 0; j < particles.N; j++) {
            if (i == j) {
                continue;
            }

            dx = particles.x[i] - particles.x[j];
            dy = particles.y[i] - particles.y[j];
            box.min_vector_pbc(dx, dy);
            dist_sq = dx*dx + dy*dy;

            // cutoff check -- don't know if needed
            if (dist_sq > cutoff*cutoff) {
                continue;
            }

            dist = std::sqrt(dist_sq);
            force = wca_force(dist, sigma, epsilon);

            // get the force to be in the correct direction
            fx_wca += force*dx / dist;
            fy_wca += force*dy / dist;
            energy += 0.5 * wca_potential(dist, sigma, epsilon);
            virial += 0.5 * force * dist;
        }

        particles.fx_wca[i] = fx_wca;
        particles.fy_wca[i] = fy_wca;
        particles.energy[i] = energy;
        particles.virial[i] = virial;
    }
}

void active_forces(ParticleData& particles, double active_force) {
    for (int i = 0; i < particles.N; i++) {
        particles.fax[i] = active_force * std::cos(particles.theta[i]);
        particles.fay[i] = active_force * std::sin(particles.theta[i]);
    }
}

void overdamped_velocities(ParticleData& particles, double gamma) {
    for (int i = 0; i < particles.N; i++) {
        particles.vx[i] = (particles.fx_wca[i] + particles.fax[i]) / gamma;
        particles.vy[i] = (particles.fy_wca[i] + particles.fay[i]) / gamma;
    }
}

}  // namespace md
