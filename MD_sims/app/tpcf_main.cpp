// Two-point correlation function xi(r) of every frame of an md_sim run.
// Usage: md_tpcf <run dir> [--rmax R] [--nbins N] [--out NAME]
//
// Reads <run dir>/xyz/traj.xyz and writes <run dir>/tpcf.txt (or NAME), one line per
// frame: step xi(r_1) ... xi(r_n). The bins are N equal bins over [0, R].

#include <algorithm>
#include <exception>
#include <filesystem>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <stdexcept>
#include <string>
#include <vector>

#include "tpcf.hpp"
#include "xyz_reader.hpp"

static void usage(const char *prog) {
    std::cerr << "usage: " << prog
              << " <run dir> [--rmax R] [--nbins N] [--out NAME]\n"
              << "  defaults: --rmax 6.0 --nbins 30 --out tpcf.txt\n";
}

int main(int argc, char **argv) {
    if (argc < 2) {
        usage(argv[0]);
        return 1;
    }

    try {
        std::filesystem::path run = argv[1];
        double rmax = 6.0;
        size_t nbins = 30;
        std::string out_name = "tpcf.txt";

        for (int i = 2; i < argc; i++) {
            std::string arg = argv[i];
            bool has_value = (i + 1 < argc);
            if (arg == "--rmax" && has_value) {
                rmax = std::stod(argv[i + 1]);
                i++;
            } else if (arg == "--out" && has_value) {
                out_name = argv[i + 1];
                i++;
            } else if (arg == "--nbins" && has_value) {
                nbins = std::stoul(argv[i + 1]);
                i++;
            } else {
                usage(argv[0]);
                return 1;
            }
        }
        if (rmax <= 0.0 || nbins == 0) {
            throw std::invalid_argument("--rmax and --nbins must be positive");
        }

        std::filesystem::path xyz_path = run / "xyz" / "traj.xyz";
        std::filesystem::path out_path = run / out_name;

        std::ifstream in(xyz_path);
        if (!in) {
            throw std::runtime_error("cannot open " + xyz_path.string());
        }
        std::ofstream out(out_path);
        if (!out) {
            throw std::runtime_error("cannot write " + out_path.string());
        }

        std::vector<double> rbins = md::dist_bins(rmax, nbins);
        md::write_tpcf_header(out, rbins);

        std::cout << std::fixed << std::setprecision(3);
        md::XyzFrame frame;
        int n_frames = 0;
        while (md::read_xyz_frame(in, frame)) {
            size_t N = frame.pos[0].size();
            if (N < 2) {
                throw std::runtime_error("step " + std::to_string(frame.step) +
                                         ": need at least 2 particles");
            }

            // beyond half the box the shells are cut off by the periodic wrap
            double half_box = 0.5 * std::min(frame.box.Lx, frame.box.Ly);
            if (rmax > half_box) {
                throw std::runtime_error(
                    "--rmax " + std::to_string(rmax) + " is more than half the " +
                    "box (" + std::to_string(half_box) + ") at step " +
                    std::to_string(frame.step));
            }

            std::vector<int> counts = md::pair_counts(frame.pos, rbins, frame.box);
            std::vector<double> xi = md::tpcf(counts, rbins, N, frame.box);
            md::write_tpcf_row(out, frame.step, xi);

            // progress line: the tallest peak and where it is
            size_t peak = 0;
            for (size_t k = 1; k < xi.size(); k++) {
                if (xi[k] > xi[peak]) {
                    peak = k;
                }
            }
            double peak_r = 0.5 * (rbins[peak] + rbins[peak + 1]);
            std::cout << "step " << frame.step << ": max xi = " << xi[peak]
                      << " at r = " << peak_r << "\n";
            n_frames++;
        }

        std::cout << "wrote " << n_frames << " frames to " << out_path.string()
                  << "\n";
    } catch (const std::exception &e) {
        std::cerr << "error: " << e.what() << "\n";
        return 1;
    }

    return 0;
}
