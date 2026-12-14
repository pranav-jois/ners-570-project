#include <vector>
#include <cmath>
#include <iomanip>
#include <iostream>
#include <numbers>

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

    std::vector<int> pair_counts(const std::vector<std::vector<double>> &pos,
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

    std::vector<double> tpcf(const std::vector<int> &counts,
                             const std::vector<double> &rbins,
                             size_t N, const Box &box)
    {
        size_t len = counts.size();
        std::vector<double> xi(len);

        double area = box.area();
        double n_pairs = static_cast<double>(N) * (static_cast<double>(N) - 1.0);

        for (size_t k = 0; k < len; k++)
        {
            double r1 = rbins[k];
            double r2 = rbins[k + 1];
            double shell = std::numbers::pi * (r2 * r2 - r1 * r1);

            // expected ordered pairs in the shell for an ideal gas
            double rr = n_pairs * shell / area;

            // counts holds each pair once, rr counts both orderings
            double dd = 2.0 * counts[k];

            xi[k] = dd / rr - 1.0;
        }
        return xi;
    }

    void write_tpcf_header(std::ostream &out, const std::vector<double> &rbins)
    {
        std::ios_base::fmtflags old_flags = out.flags();
        std::streamsize old_precision = out.precision();
        out << std::fixed << std::setprecision(4);

        out << "# step  xi at r =";
        size_t len = rbins.size() - 1;
        for (size_t k = 0; k < len; k++)
        {
            double centre = 0.5 * (rbins[k] + rbins[k + 1]);
            out << ' ' << centre;
        }
        out << '\n';

        out.flags(old_flags);
        out.precision(old_precision);
    }

    void write_tpcf_row(std::ostream &out, int step,
                        const std::vector<double> &xi)
    {
        std::ios_base::fmtflags old_flags = out.flags();
        std::streamsize old_precision = out.precision();
        out << std::fixed << std::setprecision(6);

        out << step;
        for (size_t k = 0; k < xi.size(); k++)
        {
            out << ' ' << xi[k];
        }
        out << '\n';

        out.flags(old_flags);
        out.precision(old_precision);
    }
}
