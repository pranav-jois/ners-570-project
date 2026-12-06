// Unit tests for the md::Simulation harness: setup, output timing, and error
// handling. Returns non-zero on failure so CTest reports it.
//
// initialize() and evolve_particles() are still stubs, so these tests check
// the harness structure, not the physics. They keep working once those are
// implemented.
#include <cmath>
#include <cstdio>
#include <fstream>
#include <iostream>
#include <stdexcept>
#include <string>
#include <vector>

#include "params.hpp"
#include "simulation.hpp"

static int failures = 0;

static void check(bool ok, const std::string& what) {
    if (!ok) {
        std::cerr << "FAILED: " << what << "\n";
        ++failures;
    }
}

static std::string list(const std::vector<int>& v) {
    std::string s;
    for (int x : v) {
        s += std::to_string(x) + " ";
    }
    return s;
}

// Timestep label and number of atoms of every frame in a trajectory file.
static void read_frame_headers(const std::string& path,
                               std::vector<int>& steps,
                               std::vector<int>& atoms) {
    std::ifstream in(path);
    std::string line;
    steps.clear();
    atoms.clear();
    while (std::getline(in, line)) {
        if (line == "ITEM: TIMESTEP") {
            std::getline(in, line);
            steps.push_back(std::stoi(line));
        } else if (line == "ITEM: NUMBER OF ATOMS") {
            std::getline(in, line);
            atoms.push_back(std::stoi(line));
        }
    }
}

static md::SimParams small_params(const std::string& output_file) {
    md::SimParams p;
    p.N = 100;
    p.rho = 0.25;   // box side sqrt(100 / 0.25) = 20
    p.output_file = output_file;
    return p;
}

static void test_setup() {
    const std::string path = "sim_test_setup.lammpstrj";
    const md::Simulation sim(small_params(path));
    check(std::abs(sim.get_box().Lx - 20.0) < 1e-12 &&
              std::abs(sim.get_box().Ly - 20.0) < 1e-12,
          "setup: box is square with side sqrt(N / rho)");
    check(std::abs(sim.get_particles().N / sim.get_box().area() - 0.25) < 1e-12,
          "setup: N / area equals rho");
    std::remove(path.c_str());
}

// Frame 0 is the starting configuration; after that a frame is written
// every output_freq steps, labeled with the number of steps taken.
static void check_frames(int num_timesteps, int output_freq,
                         const std::vector<int>& expected) {
    const std::string path = "sim_test_frames.lammpstrj";
    md::SimParams p = small_params(path);
    p.num_timesteps = num_timesteps;
    p.output_freq = output_freq;

    md::Simulation sim(p);
    const int n_before = sim.get_particles().N;
    sim.run();

    std::vector<int> steps, atoms;
    read_frame_headers(path, steps, atoms);
    const std::string label = "frames (" + std::to_string(num_timesteps) +
                              " steps, every " + std::to_string(output_freq) +
                              "): ";

    check(steps == expected, label + "expected " + list(expected) +
                                 "got " + list(steps));
    check(sim.get_particles().N == n_before,
          label + "particle count unchanged by run()");

    bool counts_match = true;
    for (int n : atoms) {
        counts_match = counts_match && n == n_before;
    }
    check(counts_match, label + "every frame has the same number of atoms");
    std::remove(path.c_str());
}

static void test_output_timing() {
    check_frames(10, 5, {0, 5, 10});
    check_frames(3, 1, {0, 1, 2, 3});
    check_frames(7, 3, {0, 3, 6});   // step 7 isn't a multiple of 3
    check_frames(4, 10, {0});        // only the starting configuration
}

static void test_box_too_small() {
    md::SimParams p = small_params("sim_test_small.lammpstrj");
    p.N = 4;
    p.rho = 1.0;  // L = 2, under 3 cells of width wca_cutoff(1) = 1.12
    bool threw = false;
    try {
        md::Simulation sim(p);
    } catch (const std::invalid_argument&) {
        threw = true;
    }
    check(threw, "errors: a box under 3 cells wide throws at construction");
    std::remove("sim_test_small.lammpstrj");
}

static void test_bad_output_path() {
    bool threw = false;
    try {
        md::Simulation sim(small_params("no_such_directory/out.lammpstrj"));
    } catch (const std::runtime_error&) {
        threw = true;
    }
    check(threw, "errors: an unwritable output path throws at construction");
}

int main() {
    test_setup();
    test_output_timing();
    test_box_too_small();
    test_bad_output_path();

    if (failures == 0) std::cout << "All simulation tests passed.\n";
    return failures == 0 ? 0 : 1;
}
