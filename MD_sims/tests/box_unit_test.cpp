// Unit tests for md::Box: construction, wrap, and min_vector_pbc.
// Returns non-zero on failure so CTest reports it.
#include <cmath>
#include <initializer_list>
#include <iostream>
#include <limits>
#include <random>
#include <sstream>
#include <string>

#include "box.hpp"

static int failures = 0;

static void check(bool ok, const std::string& what) {
    if (!ok) {
        std::cerr << "FAILED: " << what << "\n";
        ++failures;
    }
}

// Print a double with every digit, so values one roundoff step apart look
// different. (std::to_string always rounds to 6 decimals.)
static std::string full(double v) {
    std::ostringstream out;
    out.precision(17);
    out << v;
    return out.str();
}

static bool near(double a, double b, double tol = 1e-12) {
    return std::abs(a - b) <= tol;
}

// True if x is inside [-L/2, L/2): lower edge included, upper edge excluded.
static bool inside(double x, double L) {
    return x >= -0.5 * L && x < 0.5 * L;
}

// True if a and b differ by a whole number of box lengths (the same point in
// a periodic box).
static bool same_periodic_point(double a, double b, double L) {
    const double k = (a - b) / L;
    return std::abs(k - std::round(k)) < 1e-9;
}

static void test_construction() {
    const md::Box empty;
    check(empty.Lx == 0.0 && empty.Ly == 0.0, "default box has zero size");

    const md::Box box(10.0, 6.0);
    check(box.Lx == 10.0 && box.Ly == 6.0, "constructor sets Lx and Ly");
    check(box.area() == 60.0, "area is Lx * Ly");
}

static void test_wrap_examples() {
    const md::Box box(10.0, 6.0);  // x in [-5, 5), y in [-3, 3)
    double x, y;

    x = 1.5; y = -2.0;
    box.wrap(x, y);
    check(x == 1.5 && y == -2.0, "wrap: a point already inside is unchanged");

    x = 5.5; y = 0.0;
    box.wrap(x, y);
    check(near(x, -4.5), "wrap: leaving on the right re-enters on the left");

    x = -5.5; y = 0.0;
    box.wrap(x, y);
    check(near(x, 4.5), "wrap: leaving on the left re-enters on the right");

    x = 0.0; y = 3.5;
    box.wrap(x, y);
    check(near(y, -2.5), "wrap: y wraps with Ly, not Lx");

    x = -5.0; y = -3.0;
    box.wrap(x, y);
    check(x == -5.0 && y == -3.0,
          "wrap: the lower edge -L/2 is inside and stays put");

    x = 5.0; y = 3.0;
    box.wrap(x, y);
    check(x == -5.0 && y == -3.0, "wrap: the upper edge +L/2 maps to -L/2");

    x = -27.0; y = 13.5;
    box.wrap(x, y);
    check(near(x, 3.0) && near(y, 1.5),
          "wrap: positions several boxes away come back inside");
}

// Values one floating-point step away from the box edges, where roundoff can
// push a result just outside the box.
static void test_wrap_roundoff() {
    const md::Box box(10.0, 10.0);
    const double inf = std::numeric_limits<double>::infinity();

    for (double edge : {-25.0, -15.0, -5.0, 5.0, 15.0, 25.0}) {
        for (double toward : {-inf, inf}) {
            const double start = std::nextafter(edge, toward);
            double x = start, y = 0.0;
            box.wrap(x, y);
            check(inside(x, box.Lx),
                  "wrap roundoff: " + full(start) + " (one step from " +
                      full(edge) + ") lands inside the box, got " + full(x));
        }
    }

    // A point one step inside the upper edge is already inside, so it must
    // not move.
    const double just_inside = std::nextafter(5.0, 0.0);
    double x = just_inside, y = 0.0;
    box.wrap(x, y);
    check(x == just_inside,
          "wrap roundoff: a point just inside +L/2 is unchanged");
}

// Positions far outside the box, like those from a simulation that has blown
// up. The number of boxes to shift by is larger than an int can hold.
static void test_wrap_large() {
    const md::Box box(10.0, 10.0);

    double x = 1e12 + 2.5, y = -1e12 - 2.5;
    box.wrap(x, y);
    check(near(x, 2.5) && near(y, -2.5),
          "wrap large: 1e12 + 2.5 wraps to 2.5 (got x = " + full(x) +
              ", y = " + full(y) + ")");
}

// Many random positions: every result is inside the box and is the same
// periodic point.
static void test_wrap_random() {
    const md::Box box(7.3, 4.1);
    std::mt19937_64 gen(12345);
    std::uniform_real_distribution<double> dist(-100.0, 100.0);

    int outside = 0, moved_wrongly = 0;
    for (int i = 0; i < 100000; ++i) {
        const double x0 = dist(gen), y0 = dist(gen);
        double x = x0, y = y0;
        box.wrap(x, y);
        if (!inside(x, box.Lx) || !inside(y, box.Ly)) ++outside;
        if (!same_periodic_point(x, x0, box.Lx) ||
            !same_periodic_point(y, y0, box.Ly)) ++moved_wrongly;
    }
    check(outside == 0, "wrap random: " + std::to_string(outside) +
                            " results outside the box");
    check(moved_wrongly == 0,
          "wrap random: " + std::to_string(moved_wrongly) +
              " results moved by a non-whole number of boxes");
}

static void test_min_vector_examples() {
    const md::Box box(10.0, 6.0);
    double dx, dy;

    dx = 2.0; dy = -1.0;
    box.min_vector_pbc(dx, dy);
    check(dx == 2.0 && dy == -1.0,
          "min_vector: short separations are unchanged");

    dx = 9.0; dy = 0.0;
    box.min_vector_pbc(dx, dy);
    check(near(dx, -1.0), "min_vector: 9 apart in a box of 10 is really -1");

    dx = -9.0; dy = 0.0;
    box.min_vector_pbc(dx, dy);
    check(near(dx, 1.0), "min_vector: -9 apart in a box of 10 is really +1");

    dx = 0.0; dy = 5.0;
    box.min_vector_pbc(dx, dy);
    check(near(dy, -1.0), "min_vector: y uses Ly, not Lx");

    dx = 23.0; dy = -14.0;
    box.min_vector_pbc(dx, dy);
    check(near(dx, 3.0) && near(dy, -2.0),
          "min_vector: separations several boxes away reduce correctly");

    dx = 5.0; dy = 0.0;
    box.min_vector_pbc(dx, dy);
    check(near(std::abs(dx), 5.0),
          "min_vector: exactly half a box stays half a box (either sign)");
}

// Two particles on opposite edges of the box are really neighbors. This is the
// case the force loop depends on.
static void test_neighbors_across_boundary() {
    const md::Box box(10.0, 10.0);
    const double x1 = -4.9, y1 = 0.0;
    const double x2 = 4.8, y2 = 0.0;

    double dx = x2 - x1, dy = y2 - y1;  // 9.7 without periodic boundaries
    box.min_vector_pbc(dx, dy);
    const double r = std::sqrt(dx * dx + dy * dy);
    check(near(r, 0.3, 1e-12),
          "particles at x = -4.9 and x = 4.8 are 0.3 apart through the wall");
}

// Many random separations: every result is the shortest one and the same
// periodic vector.
static void test_min_vector_random() {
    const md::Box box(7.3, 4.1);
    std::mt19937_64 gen(6789);
    std::uniform_real_distribution<double> dist(-50.0, 50.0);

    int too_long = 0, moved_wrongly = 0, not_antisymmetric = 0;
    for (int i = 0; i < 100000; ++i) {
        const double dx0 = dist(gen), dy0 = dist(gen);

        double dx = dx0, dy = dy0;
        box.min_vector_pbc(dx, dy);
        if (std::abs(dx) > 0.5 * box.Lx + 1e-12 ||
            std::abs(dy) > 0.5 * box.Ly + 1e-12) ++too_long;
        if (!same_periodic_point(dx, dx0, box.Lx) ||
            !same_periodic_point(dy, dy0, box.Ly)) ++moved_wrongly;

        // The separation from j to i must be minus the separation from i to j.
        double rx = -dx0, ry = -dy0;
        box.min_vector_pbc(rx, ry);
        if (!near(rx, -dx, 1e-9) || !near(ry, -dy, 1e-9)) ++not_antisymmetric;
    }
    check(too_long == 0, "min_vector random: " + std::to_string(too_long) +
                             " results longer than half a box");
    check(moved_wrongly == 0,
          "min_vector random: " + std::to_string(moved_wrongly) +
              " results changed by a non-whole number of boxes");
    check(not_antisymmetric == 0,
          "min_vector random: " + std::to_string(not_antisymmetric) +
              " pairs where d(j,i) != -d(i,j)");
}

int main() {
    test_construction();
    test_wrap_examples();
    test_wrap_roundoff();
    test_wrap_large();
    test_wrap_random();
    test_min_vector_examples();
    test_neighbors_across_boundary();
    test_min_vector_random();

    if (failures == 0) std::cout << "All box tests passed.\n";
    return failures == 0 ? 0 : 1;
}
