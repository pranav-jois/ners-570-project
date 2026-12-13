#include <vector>
#include <cmath>
#include <iostream>

#include "tpcf.hpp"




namespace md {

    double distance(const Box &box, double x1, double y1, double x2, double y2)
    {
        double dx, dy;

        dx = x1 - x2;
        dy = y1 - y2;
        box.min_vector_pbc(dx, dy);

        return std::sqrt(dx * dx + dy * dy);
    }


    std::vector<double> dist_bins(double rmax, size_t nbins) {
        std::vector<double> rbins(nbins+1, 0);
        double width = rmax / nbins;

        for (size_t i = 0; i < nbins + 1; i++) {
           rbins[i] = i*width;
        }
        return rbins;
    }

    std::vector<int> tpcf_naive(const std::vector<std::vector<double>> &pos,
                                const std::vector<double> &rbins, const Box &box)
    {
        int len = rbins.size() - 1;
        std::vector<int> counts(len, 0);
        size_t N = pos[0].size();
        double bin_width = rbins[1] - rbins[0];

        for (size_t i = 0; i < N; i++)
        {
            for (size_t j = 0; j < i; j++)
            {
                double r = distance(box, pos[0][i], pos[1][i],
                    pos[0][j], pos[1][j]);
                // assuming rbins[0] <= 0, evenly spaced rbins, and ordered rbins array
                // apply offset and divide by bin width
                // to determine which count bin to increment
                int bin = (r - rbins[0]) / bin_width;
                if (bin >= len) {
                    continue;
                }
                else {
                    counts[bin]++;
                }
            }
        }
        return counts;
    }
}
