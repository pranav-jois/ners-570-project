#include "tpcf.hpp"

#include <vector>
#include <cmath>

double distance(std::vector<double> &x, std::vector<double> &y) {
    double dx, dy, dist;

    dx = x[0] - x[1];
    dy = y[0] - y[1];
    dist = dx*dx + dy*dy;
    dist = std::sqrt(dist);
    return dist;
}

double tpcf_naive(std::vector<std::vector<double>> &pos,
    std::vector<double> &rbins)
{
    std::vector<int> counts(rbins.size(), 0);
    int N = 1000;

    for (int i = 0; i < N; i++) {
        for (int j = 0; j < i; j++) {
            std::vector<double> x = {pos[0][i], pos[0][j]};
            std::vector<double> y = {pos[1][i], pos[1][j]};
            double r = distance(x, y);
            // assuming evenly spaced bins, and ordered rbins array
            // apply offset and divide by bin width
            // to determine which count bin to increment 
            int bin = (r-rbins[0]) / (rbins[1] - rbins[0]);
            count[bin]++;
        }
    }
}