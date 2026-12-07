#pragma once

#include <vector>

namespace md {

// Struct that stores all the important particle data
struct ParticleData {
    int N = 0;                      // number of particles
    std::vector<double> x, y;       // x and y arrays with positions
    std::vector<double> theta;      // bearing (active force along
                                    // (cos theta, sin theta))
    std::vector<double> fx_wca, fy_wca; // WCA (pair) force on each particle
    std::vector<double> fax, fay;   // active force F_a * (cos theta, sin theta)
    std::vector<double> vx, vy;     // velocity; overdamped, so
                                    // v = (F_wca + F_active) / gamma
    std::vector<double> energy;     // WCA potential energy of each particle:
                                    // half of every pair energy it is in, so
                                    // the sum over particles is the total
    std::vector<double> virial;     // per-particle pair virial
                                    // 1/2 sum_j r_ij . F_ij (sums to the total)
    std::vector<int> tag;           // immutable tag for each particle

    // Function which defines/resizes the data
    void resize(int n) {
        N = n;
        x.resize(n);
        y.resize(n);
        theta.resize(n);
        fx_wca.resize(n);
        fy_wca.resize(n);
        fax.resize(n);
        fay.resize(n);
        vx.resize(n);
        vy.resize(n);
        energy.resize(n);
        virial.resize(n);
        tag.resize(n);
    }
};

}  // namespace md
