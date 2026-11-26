#pragma once

#include <vector>

namespace md{

    // Struct that stores all the important particle data
    struct ParticleData {
        std::vector<double> x, y;
        std::vector<double> theta;
        std::vector<double> fx, fy;
        std::vector<size_t> tag;

        // Function which defines/resizes the data
        void resize(int n) {
            x.resize(n);
            y.resize(n);
            theta.resize(n);
            fx.resize(n);
            fy.resize(n);
            tag.resize(n);
        }
    };
}  // namespace md