#pragma once

#include <vector>

namespace md {

// Struct that stores all the important particle data
struct ParticleData {
    int N = 0;                      // number of particles
    std::vector<double> x, y;       // x and y arrays with positions
    std::vector<double> theta;      // bearing
    std::vector<double> fx, fy;     // force component arrays
    std::vector<int> tag;           // immutable tag for each particle

    // Function which defines/resizes the data
    void resize(int n) {
        N = n;
        x.resize(n);
        y.resize(n);
        theta.resize(n);
        fx.resize(n);
        fy.resize(n);
        tag.resize(n);
    }
};

}  // namespace md
