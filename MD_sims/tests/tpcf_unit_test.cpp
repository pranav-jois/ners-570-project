// Unit tests for the two-point correlation function.
// Returns non-zero on failure so CTest reports it.
#include <cmath>
#include <iostream>
#include <numbers>
#include <string>
#include <vector>

#include "box.hpp"
#include "tpcf.hpp"

static int failures = 0;

static void check(bool ok, const std::string& what) {
    if (!ok) {
        std::cerr << "FAILED: " << what << "\n";
        ++failures;
    }
}

static bool near(double a, double b, double tol = 1e-12) {
    return std::abs(a - b) <= tol;
}

// Compare two numbers and report both values on failure.
static void check_near(double got, double want, const std::string& what) {
    const bool ok = near(got, want);
    check(ok, what + ": expected " + std::to_string(want) + ", got " +
                  std::to_string(got));
}

// need this to build failure text
static std::string str(const std::vector<int>& v) {
    std::string out = "{";
    for (size_t i = 0; i < v.size(); i++) {
        if (i > 0) out += ", ";
        out += std::to_string(v[i]);
    }
    return out + "}";
}

// Compare two lists of counts and report both on failure.
static void check_counts(const std::vector<int>& got,
                         const std::vector<int>& want,
                         const std::string& what) {
    const bool same = (got == want);
    check(same, what + ": expected " + str(want) + ", got " + str(got));
}

// All distance tests use a 12 x 10 box: x in [-6, 6) and y in [-5, 5).
// Lx != Ly on purpose, so mixing up x and y fails a test.
static const double Lx = 12.0;
static const double Ly = 10.0;

static void test_distance_to_box_edges() {
    const md::Box box(Lx, Ly);
    double r;

    // centre (0, 0) to the lower x edge (-6, 0) and the lower y edge (0, -5)
    r = md::distance(box, 0.0, 0.0, -6.0, 0.0);
    check_near(r, Lx / 2, "distance: centre to lower x edge is Lx/2");
    r = md::distance(box, 0.0, 0.0, 0.0, -5.0);
    check_near(r, Ly / 2, "distance: centre to lower y edge is Ly/2");

    // The upper edges (6, 0) and (0, 5) are the same physical points as the
    // lower ones, since the box is [-L/2, L/2). Exactly half a box is where
    // the wrap's rounding decides which way to go.
    r = md::distance(box, 0.0, 0.0, 6.0, 0.0);
    check_near(r, Lx / 2, "distance: centre to upper x edge is Lx/2");
    r = md::distance(box, 0.0, 0.0, 0.0, 5.0);
    check_near(r, Ly / 2, "distance: centre to upper y edge is Ly/2");

    // just short of half a box: the wrap must not switch sides early
    r = md::distance(box, 0.0, 0.0, 5.9, 0.0);
    check_near(r, 5.9, "distance: centre to x = 5.9");
    r = md::distance(box, 0.0, 0.0, 0.0, 4.9);
    check_near(r, 4.9, "distance: centre to y = 4.9");

    // the argument order must not matter
    r = md::distance(box, -6.0, 0.0, 0.0, 0.0);
    check_near(r, Lx / 2, "distance: x edge to centre is Lx/2");
    r = md::distance(box, 0.0, -5.0, 0.0, 0.0);
    check_near(r, Ly / 2, "distance: y edge to centre is Ly/2");
}

// Without wrapping, these pairs are 11 (x) and 9 (y) apart; through the
// periodic boundary they are 1 apart.
static void test_distance_across_boundary() {
    const md::Box box(Lx, Ly);
    double r;

    r = md::distance(box, 5.5, 2.0, -5.5, 2.0);
    check_near(r, 1.0, "distance: pair across the x boundary");
    r = md::distance(box, 1.0, -4.5, 1.0, 4.5);
    check_near(r, 1.0, "distance: pair across the y boundary");

    // both axes wrap at once: dx = 11 -> 1 and dy = 9 -> 1
    const double root_two = std::sqrt(2.0);
    r = md::distance(box, 5.5, 4.5, -5.5, -4.5);
    check_near(r, root_two, "distance: pair across the corner");
}

static void test_distance_pythagoras() {
    const md::Box box(Lx, Ly);
    double r;

    r = md::distance(box, -2.0, -2.0, 1.0, 2.0);
    check_near(r, 5.0, "distance: dx = 3, dy = 4");
    r = md::distance(box, 1.0, 2.0, -2.0, -2.0);
    check_near(r, 5.0, "distance: dx = 3, dy = 4 with the points swapped");
    r = md::distance(box, -2.0, -2.0, -2.0, -2.0);
    check_near(r, 0.0, "distance: a point and itself");
}

static void test_dist_bins() {
    // 3 equal bins over [0, 5] need 4 edges: 0, 5/3, 10/3, 5
    const std::vector<double> edges = md::dist_bins(5.0, 3);

    const size_t n_edges = edges.size();
    check(n_edges == 4, "dist_bins: 3 bins give 4 edges, got " +
                            std::to_string(n_edges));
    if (n_edges != 4) return;  // the checks below index into edges

    const bool first_is_zero = (edges[0] == 0.0);
    check(first_is_zero, "dist_bins: first edge is exactly 0");
    check_near(edges[1], 5.0 / 3.0, "dist_bins: second edge");
    check_near(edges[2], 10.0 / 3.0, "dist_bins: third edge");
    check_near(edges[3], 5.0, "dist_bins: last edge is rmax");
}

static std::vector<int> counts_of(const std::vector<std::vector<double>>& pos,
                             double rmax, size_t nbins) {
    const md::Box box(Lx, Ly);
    const std::vector<double> rbins = md::dist_bins(rmax, nbins);
    return md::pair_counts(pos, rbins, box);
}

static void test_tpcf_one_count_per_bin() {
    const std::vector<std::vector<double>> pos = {
        {-2.7, -1.8, 0.9, 2.7},
        {0.0, 0.0, 0.0, 0.0},
    };
    const std::vector<int> counts = counts_of(pos, 6.0, 6);
    check_counts(counts, {1, 1, 1, 1, 1, 1},
                 "tpcf: pairs evenly spread over bins");
}

static void test_tpcf_all_pairs_in_one_bin() {
    std::vector<double> x(10);
    std::vector<double> y(10, 0.0);
    for (int k = 0; k < 10; k++) {
        x[k] = 0.05 * k;
    }
    const std::vector<std::vector<double>> pos = {x, y};
    const std::vector<int> counts = counts_of(pos, 5.0, 5);
    check_counts(counts, {45, 0, 0, 0, 0}, "tpcf: tight cluster");
}

static void test_tpcf_drops_pairs_beyond_rmax() {
    std::vector<double> x(10);
    std::vector<double> y(10, 0.0);
    for (int k = 0; k < 9; k++) {
        x[k] = 0.05 * k;
    }
    x[9] = -5.0;
    y[9] = 4.0;
    const std::vector<std::vector<double>> pos = {x, y};
    const std::vector<int> counts = counts_of(pos, 5.0, 5);
    check_counts(counts, {36, 0, 0, 0, 0},
                 "tpcf: pairs beyond rmax are dropped");
}

static void test_tpcf_bin_edges() {
    // bins [0, 1), [1, 2), [2, 3)
    // a pair exactly on an inner edge goes in the upper bin
    const std::vector<std::vector<double>> on_edge = {{0.0, 1.0}, {0.0, 0.0}};
    const std::vector<int> edge_counts = counts_of(on_edge, 3.0, 3);
    check_counts(edge_counts, {0, 1, 0},
                 "tpcf: distance exactly 1 is in bin [1, 2)");

    // a pair exactly at rmax is outside the last bin, so it is dropped
    const std::vector<std::vector<double>> at_rmax = {{-1.5, 1.5}, {0.0, 0.0}};
    const std::vector<int> rmax_counts = counts_of(at_rmax, 3.0, 3);
    check_counts(rmax_counts, {0, 0, 0},
                 "tpcf: distance exactly rmax is dropped");
}

static void test_tpcf_periodic_wrap() {
    // (5.5, 2) and (-5, 2) are 10.5 apart in x without wrapping, which is
    // beyond rmax and would be dropped. Through the boundary they are 1.5
    // apart: bin [1, 2).
    const std::vector<std::vector<double>> pos = {{5.5, -5.0}, {2.0, 2.0}};
    const std::vector<int> counts = counts_of(pos, 3.0, 3);
    check_counts(counts, {0, 1, 0}, "tpcf: pair across the boundary");
}

static void test_tpcf_ten_particles() {
    const std::vector<std::vector<double>> pos = {
        {0.0, -6.0, 0.0, 5.5, -5.5, -2.0, 1.0, 3.0, -4.0, 2.0},  // x
        {0.0, 0.0, -5.0, 2.0, 2.0, -2.0, 2.0, -3.0, 4.0, 3.5},   // y
    };
    const std::vector<int> counts = counts_of(pos, 8.0, 4);

    const size_t n_counts = counts.size();
    check(n_counts == 4, "tpcf: 4 bins give 4 counts, got " +
                             std::to_string(n_counts));

    int total = 0;
    for (int c : counts) total += c;
    check(total == 45, "tpcf: all 45 pairs are counted once, got " +
                           std::to_string(total) + " in " + str(counts));
}

// Box of area 20 pi, so the pi in the shell area cancels and the expected
// pair counts below are rational.
static void test_ideal_gas() {
    const double pi = std::numbers::pi;
    const md::Box box(4.0 * pi, 5.0);
    const std::vector<double> rbins = {0.0, 1.0, 2.0, 3.0};

    // N = 16: ordered pairs in the shell [k, k+1) are
    //   N (N - 1) pi (2k + 1) / (20 pi) = 12 (2k + 1)
    // so the unordered counts are 6, 18, 30 and xi is 0 everywhere.
    const std::vector<int> counts = {6, 18, 30};
    const std::vector<double> xi = md::tpcf(counts, rbins, 16, box);

    const size_t n_xi = xi.size();
    check(n_xi == 3, "tpcf: 3 bins give 3 values, got " +
                         std::to_string(n_xi));
    if (n_xi != 3) return;

    check_near(xi[0], 0.0, "tpcf: ideal gas, bin 0");
    check_near(xi[1], 0.0, "tpcf: ideal gas, bin 1");
    check_near(xi[2], 0.0, "tpcf: ideal gas, bin 2");
}

static void test_hand_computed() {
    const double pi = std::numbers::pi;
    const md::Box box(Lx, Ly);  // area 120
    const std::vector<double> rbins = {0.0, 2.0, 4.0};

    // N = 4: N (N - 1) = 12.
    //   bin [0, 2): RR = 12 * 4 pi / 120 = 0.4 pi
    //   bin [2, 4): RR = 12 * 12 pi / 120 = 1.2 pi
    // counts 3 and 1 are 6 and 2 ordered pairs.
    const std::vector<int> counts = {3, 1};
    const std::vector<double> xi = md::tpcf(counts, rbins, 4, box);

    const size_t n_xi = xi.size();
    check(n_xi == 2, "tpcf: 2 bins give 2 values, got " +
                         std::to_string(n_xi));
    if (n_xi != 2) return;

    check_near(xi[0], 6.0 / (0.4 * pi) - 1.0, "tpcf: bin [0, 2)");
    check_near(xi[1], 2.0 / (1.2 * pi) - 1.0, "tpcf: bin [2, 4)");
}

static void test_empty_bin() {
    const md::Box box(Lx, Ly);
    const std::vector<double> rbins = {0.0, 2.0, 4.0};

    // no pairs at all in a bin means DD = 0, so xi is exactly -1
    const std::vector<int> counts = {0, 2};
    const std::vector<double> xi = md::tpcf(counts, rbins, 4, box);

    const size_t n_xi = xi.size();
    check(n_xi == 2, "tpcf: 2 bins give 2 values, got " +
                         std::to_string(n_xi));
    if (n_xi != 2) return;

    const bool is_minus_one = (xi[0] == -1.0);
    check(is_minus_one, "tpcf: empty bin is exactly -1, got " +
                            std::to_string(xi[0]));
}

static void test_tpcf_end_to_end() {
    const double pi = std::numbers::pi;
    const md::Box box(Lx, Ly);  // area 120
    const std::vector<double> rbins = {0.0, 1.0, 2.0, 3.0};

    // two particles 1 apart: one pair in bin [1, 2), none elsewhere.
    // N (N - 1) = 2, so RR in [1, 2) is 2 * 3 pi / 120 = pi / 20
    // and the one pair is 2 ordered pairs.
    const std::vector<std::vector<double>> pos = {{0.0, 1.0}, {0.0, 0.0}};
    const std::vector<int> counts = md::pair_counts(pos, rbins, box);
    const std::vector<double> xi = md::tpcf(counts, rbins, 2, box);

    const size_t n_xi = xi.size();
    check(n_xi == 3, "tpcf: 3 bins give 3 values, got " +
                         std::to_string(n_xi));
    if (n_xi != 3) return;

    check_near(xi[0], -1.0, "tpcf: empty bin [0, 1)");
    check_near(xi[1], 2.0 / (pi / 20.0) - 1.0, "tpcf: bin [1, 2)");
    check_near(xi[2], -1.0, "tpcf: empty bin [2, 3)");
}

int main() {
    test_dist_bins();
    test_distance_to_box_edges();
    test_distance_across_boundary();
    test_distance_pythagoras();
    test_tpcf_one_count_per_bin();
    test_tpcf_all_pairs_in_one_bin();
    test_tpcf_drops_pairs_beyond_rmax();
    test_tpcf_bin_edges();
    test_tpcf_periodic_wrap();
    test_tpcf_ten_particles();
    test_ideal_gas();
    test_hand_computed();
    test_empty_bin();
    test_tpcf_end_to_end();

    if (failures == 0) std::cout << "All tpcf tests passed.\n";
    return failures == 0 ? 0 : 1;
}
