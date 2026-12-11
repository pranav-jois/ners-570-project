// End-to-end output test: run md::Simulation, then read every file it wrote
// and check the physics stored in it.
//
// Main sanity check: in every frame, for every particle, in both the LAMMPS
// dump and the GSD file, the active force has magnitude
//
//     F_a = Pe * D_r * gamma * sigma
//
// (computed here independently of SimParams::active_force()) and points
// along (cos theta, sin theta). Also checks the other stored quantities are
// consistent with each other: total force = WCA + active, v = F / gamma,
// p = m v, per-particle energy = WCA + kinetic, thermo totals = sums of the
// per-particle values, and the known WCA energy of the starting lattice.
//
// Returns non-zero on failure so CTest reports it.
#include <algorithm>
#include <cmath>
#include <cstdint>
#include <filesystem>
#include <iostream>
#include <map>
#include <string>
#include <vector>

#include "gsd_test_reader.hpp"
#include "params.hpp"
#include "simulation.hpp"
#include "text_test_readers.hpp"
#include "wca.hpp"

namespace fs = std::filesystem;
using md::TrajFormat;

static int failures = 0;

static void check(bool ok, const std::string& what) {
    if (!ok) {
        std::cerr << "FAILED: " << what << "\n";
        ++failures;
    }
}

static bool near(double a, double b, double rel = 1e-7) {
    return std::abs(a - b) <= rel * std::max(1.0, std::abs(b));
}

struct Case {
    double Pe, D_r, gamma, sigma;
};

// 100 particles on a 10 x 10 grid at rho = 0.85: spacing
// a = sqrt(1 / 0.85) = 1.0847 < 2^(1/6), so every particle overlaps its 4
// grid neighbours (diagonals at a*sqrt(2) do not) and the WCA forces and
// energies are non-zero.
static md::SimParams params_for(const Case& c, const std::string& dir) {
    md::SimParams p;
    p.N = 100;
    p.rho = 0.85 / (c.sigma * c.sigma);
    p.sigma = c.sigma;
    p.epsilon = 1.0;
    p.Pe = c.Pe;
    p.D_r = c.D_r;
    p.gamma = c.gamma;
    p.mass = 1.0;
    p.dt = 1e-4;
    p.num_timesteps = 4;
    p.output_freq = 2;  // frames at steps 0, 2, 4
    p.seed = 7;
    p.output_dir = dir;
    p.output_name = "run";
    return p;
}

static void check_case(const Case& c) {
    const std::string label =
        "Pe=" + std::to_string(c.Pe) + " D_r=" + std::to_string(c.D_r) +
        " gamma=" + std::to_string(c.gamma) +
        " sigma=" + std::to_string(c.sigma) + ": ";
    const std::string dir = "output_test_run";
    fs::remove_all(dir);
    fs::create_directories(dir);

    const md::SimParams params = params_for(c, dir);
    const double fa_expected = c.Pe * c.D_r * c.gamma * c.sigma;
    const double grid_a = c.sigma / std::sqrt(0.85);
    const double lattice_energy =
        2.0 * md::wca_potential(grid_a, params.sigma, params.epsilon);
    const std::vector<long> expected_steps = {0, 2, 4};

    {
        md::Simulation sim(params);
        sim.run();
    }

    // ------------------------------------------------ folder layout
    const std::string xyz = dir + "/xyz/run.xyz";
    const std::string gsd = dir + "/gsd/run.gsd";
    const std::string lmp = dir + "/lammps/run.lammpstrj";
    const std::string thermo = dir + "/lammps/run.thermo";
    for (const std::string& f : {xyz, gsd, lmp, thermo}) {
        check(fs::exists(f) && fs::file_size(f) > 0, label + f + " written");
    }

    // ------------------------------------------------ xyz: positions only
    bool ok = false;
    const auto xf = texttest::read_xyz(xyz, ok);
    check(ok && xf.size() == expected_steps.size(),
          label + "xyz has one frame per output step");
    for (const auto& f : xf) {
        check(f.n == params.N && f.four_columns,
              label + "xyz frames hold N lines of species + position only");
    }

    // ------------------------------------------------ lammps
    const auto lf = texttest::read_lammps(lmp, ok);
    check(ok && lf.size() == expected_steps.size(),
          label + "lammps has one frame per output step");
    double max_fa_err = 0.0, max_dir_err = 0.0, max_sum_err = 0.0,
           max_v_err = 0.0, max_e_err = 0.0;
    std::vector<double> lammps_total_energy;
    for (std::size_t k = 0; k < lf.size(); k++) {
        const auto& f = lf[k];
        check(f.step == expected_steps[k], label + "lammps step labels");
        double etot = 0.0;
        for (const auto& r : f.rows) {
            const double fa = std::hypot(r.at("f_act_x"), r.at("f_act_y"));
            max_fa_err = std::max(max_fa_err, std::abs(fa - fa_expected));
            max_fa_err = std::max(max_fa_err,
                                  std::abs(r.at("f_act") - fa_expected));
            // direction: F_act = F_a (cos theta, sin theta)
            max_dir_err = std::max(
                {max_dir_err,
                 std::abs(r.at("f_act_x") -
                          fa_expected * std::cos(r.at("theta"))),
                 std::abs(r.at("f_act_y") -
                          fa_expected * std::sin(r.at("theta")))});
            max_sum_err = std::max(
                {max_sum_err,
                 std::abs(r.at("fx") - r.at("f_wca_x") - r.at("f_act_x")),
                 std::abs(r.at("fy") - r.at("f_wca_y") - r.at("f_act_y"))});
            max_v_err = std::max(
                {max_v_err, std::abs(r.at("vx") - r.at("fx") / c.gamma),
                 std::abs(r.at("vy") - r.at("fy") / c.gamma),
                 std::abs(r.at("px") - params.mass * r.at("vx")),
                 std::abs(r.at("py") - params.mass * r.at("vy"))});
            // relative: ke ~ F^2 / gamma^2 can be large, 10 digits are stored
            max_e_err = std::max(
                max_e_err, std::abs(r.at("etot") - r.at("pe_wca") - r.at("ke")) /
                               std::max(1.0, std::abs(r.at("etot"))));
            etot += r.at("etot");
        }
        lammps_total_energy.push_back(etot);

        // frame 0 is the untouched lattice: known WCA energy per particle
        if (k == 0) {
            double max_lat_err = 0.0;
            for (const auto& r : f.rows) {
                max_lat_err = std::max(
                    max_lat_err, std::abs(r.at("pe_wca") - lattice_energy));
            }
            check(lattice_energy > 0.0 && max_lat_err < 1e-7,
                  label + "lammps frame 0: WCA energy per particle = 2 U(a)");
        }
    }
    const double tol = 1e-7 * std::max(1.0, fa_expected);
    check(max_fa_err < tol, label + "lammps: |F_active| = Pe D_r gamma sigma "
                                    "for every particle (max error " +
                                std::to_string(max_fa_err) + ")");
    check(max_dir_err < tol,
          label + "lammps: F_active along (cos theta, sin theta)");
    check(max_sum_err < tol, label + "lammps: F = F_wca + F_active");
    check(max_v_err < tol, label + "lammps: v = F / gamma and p = m v");
    check(max_e_err < 1e-7, label + "lammps: etot = pe_wca + ke");

    // ------------------------------------------------ thermo
    const auto tr = texttest::read_thermo(thermo, ok);
    check(ok && tr.size() == expected_steps.size(),
          label + "thermo has one row per output step");
    for (std::size_t k = 0; k < tr.size() && k < lammps_total_energy.size();
         k++) {
        check(near(tr[k].at("mean_active_force"), fa_expected),
              label + "thermo: mean active force = F_a");
        check(near(tr[k].at("total_energy"), lammps_total_energy[k], 1e-6),
              label + "thermo: total energy = sum of per-particle energies");
        check(std::abs(tr[k].at("net_wca_fx")) < 1e-8 &&
                  std::abs(tr[k].at("net_wca_fy")) < 1e-8,
              label + "thermo: WCA forces sum to zero (Newton's 3rd law)");
        check(near(tr[k].at("time"), expected_steps[k] * params.dt),
              label + "thermo: time = step * dt");
    }

    // ------------------------------------------------ gsd
    try {
        const gsdtest::GsdReader g(gsd);
        check(g.nframes() == expected_steps.size(),
              label + "gsd has one frame per output step");
        double gsd_fa_err = 0.0, gsd_dir_err = 0.0;
        for (std::uint64_t k = 0; k < g.nframes(); k++) {
            check(g.read<std::uint64_t>(k, "configuration/step")[0] ==
                      static_cast<std::uint64_t>(expected_steps[k]),
                  label + "gsd step labels");
            const auto fa = g.read<double>(k, "log/particles/active_force");
            const auto theta = g.read<double>(k, "log/particles/theta");
            const auto q = g.read<float>(k, "particles/orientation");
            const auto e = g.read<double>(k, "log/particles/energy");
            for (int i = 0; i < params.N; i++) {
                const double mag = std::hypot(fa[3 * i], fa[3 * i + 1]);
                gsd_fa_err = std::max(gsd_fa_err, std::abs(mag - fa_expected));
                // the orientation quaternion points the same way as F_active
                const double ang = 2.0 * std::atan2(q[4 * i + 3], q[4 * i]);
                gsd_dir_err = std::max(
                    {gsd_dir_err,
                     std::abs(fa[3 * i] - fa_expected * std::cos(theta[i])),
                     std::abs(fa[3 * i + 1] - fa_expected * std::sin(theta[i])),
                     std::abs(std::remainder(ang - theta[i], 2 * M_PI)) *
                         1e-2});
            }
            double esum = 0.0;
            for (double v : e) esum += v;
            check(near(g.read<double>(k, "log/total_energy")[0], esum, 1e-9),
                  label + "gsd: log/total_energy = sum of particle energies");
            check(near(g.read<double>(k, "log/mean_active_force")[0],
                       fa_expected),
                  label + "gsd: log/mean_active_force = F_a");
        }
        check(gsd_fa_err < tol, label + "gsd: |F_active| = Pe D_r gamma sigma "
                                        "for every particle (max error " +
                                    std::to_string(gsd_fa_err) + ")");
        check(gsd_dir_err < 1e-6 * std::max(1.0, fa_expected),
              label + "gsd: F_active along theta and the orientation");
    } catch (const std::exception& e) {
        check(false, label + "gsd: " + e.what());
    }

    fs::remove_all(dir);
}

// The helper used by the simulation agrees with the formula.
static void test_active_force_formula() {
    md::SimParams p;
    p.Pe = 20;
    p.D_r = 0.1;
    p.gamma = 1;
    p.sigma = 1;
    check(near(p.active_force(), 2.0), "F_a = Pe D_r gamma sigma (2.0)");
    p.gamma = 2.5;
    p.sigma = 1.5;
    check(near(p.active_force(), 7.5), "F_a = Pe D_r gamma sigma (7.5)");
}

// Only the listed formats are written
static void test_format_subset() {
    const std::string dir = "output_test_subset";
    fs::remove_all(dir);
    fs::create_directories(dir);
    md::SimParams p = params_for({1.0, 1.0, 1.0, 1.0}, dir);
    p.output_formats = {TrajFormat::gsd};
    {
        md::Simulation sim(p);
        sim.run();
    }
    check(fs::exists(dir + "/gsd/run.gsd"), "subset: gsd written");
    check(!fs::exists(dir + "/xyz") && !fs::exists(dir + "/lammps"),
          "subset: no folders for formats that were not requested");
    fs::remove_all(dir);
}

int main() {
    test_active_force_formula();

    const std::vector<Case> cases = {
        {0.0, 1.0, 1.0, 1.0},    // passive: no active force at all
        {1.0, 1.0, 1.0, 1.0},
        {20.0, 0.1, 1.0, 1.0},   // hoomd/init.py statepoint
        {100.0, 3.0, 1.0, 1.0},
        {20.0, 3.0, 2.5, 1.5},   // gamma and sigma != 1
    };
    for (const Case& c : cases) {
        check_case(c);
    }
    test_format_subset();

    if (failures == 0) std::cout << "All output format tests passed.\n";
    return failures == 0 ? 0 : 1;
}
