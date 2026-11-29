// Unit tests for SimParams::from_file. Returns non-zero on failure so CTest reports it.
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
                                 "Lx = 20.5\n"
                                 "Ly = 12\n"
                                 "dt = 0.005\n"
                                 "num_timesteps = 5000\n"
                                 "sigma = 1.5\n"
                                 "epsilon = 2.0\n");
    const md::SimParams p = md::SimParams::from_file(path);
    check(p.N == 400, "all keys: N");
    check(p.Lx == 20.5, "all keys: Lx");
    check(p.Ly == 12.0, "all keys: Ly");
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
    check(p.Lx == defaults.Lx && p.Ly == defaults.Ly, "partial file: box keeps defaults");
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

    const auto unknown = write_file("params_test_unknown.txt", "N = 400\n\nrho = 0.5\n");
    check_throws(unknown, "unknown key 'rho'", "error: unknown key is named");
    check_throws(unknown, ":3:", "error: unknown key reports line 3");
    std::remove(unknown.c_str());

    const auto no_equals = write_file("params_test_noequals.txt", "N 400\n");
    check_throws(no_equals, "expected 'key = value'", "error: line without '='");
    std::remove(no_equals.c_str());

    const auto bad_number = write_file("params_test_badnumber.txt", "dt = fast\n");
    check_throws(bad_number, "", "error: value that isn't a number");
    std::remove(bad_number.c_str());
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

    if (failures == 0) std::cout << "All params tests passed.\n";
    return failures == 0 ? 0 : 1;
}
