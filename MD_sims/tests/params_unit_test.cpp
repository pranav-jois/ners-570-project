// Unit tests for SimParams::from_file. Returns non-zero on failure so CTest reports it.
#include <cmath>
#include <cstdio>
#include <exception>
#include <fstream>
#include <iostream>
#include <string>

#include "params.hpp"

static int failures = 0;

static void check(bool ok, const std::string& what) {
    if (!ok) {
        std::cerr << "FAILED: " << what << "\n";
        ++failures;
    }
}

// Write `contents` to a file exactly as given (binary mode, so "\r\n" stays "\r\n").
static std::string write_file(const std::string& name, const std::string& contents) {
    std::ofstream out(name, std::ios::binary);
    out << contents;
    return name;
}

// Check that reading `path` throws, and that the error message contains `expected_text`.
static void check_throws(const std::string& path, const std::string& expected_text,
                         const std::string& what) {
    try {
        md::SimParams::from_file(path);
        check(false, what + " (no exception was thrown)");
    } catch (const std::exception& e) {
        const std::string msg = e.what();
        check(msg.find(expected_text) != std::string::npos,
              what + " (message was: '" + msg + "', expected it to contain '" + expected_text + "')");
    }
}

static void test_all_keys() {
    const auto path = write_file("params_test_all.txt",
                                 "N = 400\n"
                                 "rho = 0.25\n"
                                 "dt = 0.005\n"
                                 "num_timesteps = 5000\n"
                                 "sigma = 1.5\n"
                                 "epsilon = 2.0\n");
    const md::SimParams p = md::SimParams::from_file(path);
    check(p.N == 400, "all keys: N");
    check(p.rho == 0.25, "all keys: rho");
    check(std::abs(p.box_length() - 40.0) < 1e-12,
          "all keys: box length is sqrt(N / rho)");
    check(p.dt == 0.005, "all keys: dt");
    check(p.num_timesteps == 5000, "all keys: num_timesteps");
    check(p.sigma == 1.5, "all keys: sigma");
    check(p.epsilon == 2.0, "all keys: epsilon");
    std::remove(path.c_str());
}

static void test_missing_keys_keep_defaults() {
    const md::SimParams defaults;
    const auto path = write_file("params_test_partial.txt", "N = 64\n");
    const md::SimParams p = md::SimParams::from_file(path);
    check(p.N == 64, "partial file: N is read");
    check(p.rho == defaults.rho, "partial file: rho keeps default");
    check(p.dt == defaults.dt, "partial file: dt keeps default");
    check(p.num_timesteps == defaults.num_timesteps, "partial file: num_timesteps keeps default");
    check(p.sigma == defaults.sigma && p.epsilon == defaults.epsilon,
          "partial file: WCA parameters keep defaults");
    std::remove(path.c_str());
}

static void test_comments_and_whitespace() {
    const auto path = write_file("params_test_format.txt",
                                 "# full-line comment\n"
                                 "\n"
                                 "   \n"
                                 "N=400\n"
                                 "\tdt\t=\t0.002\t\n"
                                 "   sigma   =   1.25   \n"
                                 "epsilon = 3.0   # trailing comment\n"
                                 "   # indented comment\n");
    const md::SimParams p = md::SimParams::from_file(path);
    check(p.N == 400, "format: no spaces around '='");
    check(p.dt == 0.002, "format: tabs are trimmed");
    check(p.sigma == 1.25, "format: extra spaces are trimmed");
    check(p.epsilon == 3.0, "format: trailing comment is removed");
    std::remove(path.c_str());
}

static void test_windows_line_endings() {
    const auto path = write_file("params_test_crlf.txt",
                                 "N = 400\r\n"
                                 "\r\n"
                                 "sigma = 2.5\r\n"
                                 "# comment\r\n");
    const md::SimParams p = md::SimParams::from_file(path);
    check(p.N == 400, "CRLF: N");
    check(p.sigma == 2.5, "CRLF: sigma after a blank \\r\\n line");
    std::remove(path.c_str());
}

static void test_errors() {
    check_throws("params_test_does_not_exist.txt", "cannot open",
                 "error: missing file");

    const auto unknown = write_file("params_test_unknown.txt", "N = 400\n\nLx = 20\n");
    check_throws(unknown, "unknown key 'Lx'", "error: unknown key is named");
    check_throws(unknown, ":3:", "error: unknown key reports line 3");
    std::remove(unknown.c_str());

    const auto no_equals = write_file("params_test_noequals.txt", "N 400\n");
    check_throws(no_equals, "expected 'key = value'", "error: line without '='");
    std::remove(no_equals.c_str());

    const auto zero_rho = write_file("params_test_zerorho.txt", "rho = 0\n");
    check_throws(zero_rho, "rho must be positive", "error: rho = 0");
    std::remove(zero_rho.c_str());

    const auto neg_rho = write_file("params_test_negrho.txt", "rho = -0.3\n");
    check_throws(neg_rho, "rho must be positive", "error: negative rho");
    std::remove(neg_rho.c_str());

    const auto bad_number = write_file("params_test_badnumber.txt", "dt = fast\n");
    check_throws(bad_number, "", "error: value that isn't a number");
    std::remove(bad_number.c_str());
}

static void test_active_and_output_keys() {
    const auto path = write_file("params_test_active.txt",
                                 "Pe = 20\n"
                                 "D_r = 0.1\n"
                                 "gamma = 2.0\n"
                                 "mass = 3.0\n"
                                 "sigma = 1.5\n"
                                 "output_dir = out\n"
                                 "output_name = mips\n"
                                 "output_formats = gsd, lammps\n");
    const md::SimParams p = md::SimParams::from_file(path);
    check(p.Pe == 20 && p.D_r == 0.1 && p.gamma == 2.0 && p.mass == 3.0,
          "active keys: Pe, D_r, gamma, mass");
    check(std::abs(p.active_force() - 20 * 0.1 * 2.0 * 1.5) < 1e-12,
          "active keys: F_a = Pe D_r gamma sigma");
    check(p.output_dir == "out" && p.output_name == "mips",
          "output keys: output_dir and output_name");
    check(p.output_formats.size() == 2 &&
              p.output_formats[0] == md::TrajFormat::gsd &&
              p.output_formats[1] == md::TrajFormat::lammps,
          "output keys: output_formats list");
    std::remove(path.c_str());

    const md::SimParams defaults;
    check(defaults.output_formats.size() == 3,
          "output keys: all three formats by default");

    const auto bad_fmt = write_file("params_test_badfmt.txt",
                                    "output_formats = xyz pdb\n");
    check_throws(bad_fmt, "unknown output format 'pdb'",
                 "error: unknown output format");
    std::remove(bad_fmt.c_str());

    const auto old_key = write_file("params_test_oldkey.txt",
                                    "output_file = traj.lammpstrj\n");
    check_throws(old_key, "output_name", "error: old output_file key explains "
                                         "its replacement");
    std::remove(old_key.c_str());

    const auto zero_gamma = write_file("params_test_gamma.txt", "gamma = 0\n");
    check_throws(zero_gamma, "gamma must be positive", "error: gamma = 0");
    std::remove(zero_gamma.c_str());
}

// Run one group of checks. If from_file throws when it shouldn't, report it as a failure
// and keep going, instead of crashing before the other groups run.
static void run(void (*test)(), const std::string& name) {
    try {
        test();
    } catch (const std::exception& e) {
        check(false, name + " threw unexpectedly: " + e.what());
    }
}

int main() {
    run(test_all_keys, "all keys");
    run(test_missing_keys_keep_defaults, "missing keys");
    run(test_comments_and_whitespace, "comments and whitespace");
    run(test_windows_line_endings, "Windows line endings");
    run(test_errors, "errors");
    run(test_active_and_output_keys, "active force and output keys");

    if (failures == 0) std::cout << "All params tests passed.\n";
    return failures == 0 ? 0 : 1;
}
