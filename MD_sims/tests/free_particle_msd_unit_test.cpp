// Free active particle test: mean squared displacement (MSD) and orientation
// correlation of non-interacting active Brownian particles against the exact
// results. Returns non-zero on failure so CTest reports it.
//
// Without interactions (and with no translational noise, as in md_sim and
// HOOMD's OverdampedViscous), each particle swims at v0 = F_a / gamma along
// (cos theta, sin theta) while theta diffuses with D_r. Then, in 2D,
//
//   <cos(theta(t) - theta(0))> = exp(-D_r t)
//   MSD(t) = <|r(t) - r(0)|^2> = 2 v0^2 / D_r^2 (D_r t - 1 + exp(-D_r t))
//
// which is ballistic, (v0 t)^2, for t << 1/D_r and diffusive, 4 D_eff t with
// D_eff = v0^2 / (2 D_r), for t >> 1/D_r. This test steps the same routines
// md::Simulation uses (active_forces, then evolve_particles) with the WCA
// forces off, unwraps the periodic positions, and averages over particles
// and time origins. tools/free_particle_msd.py does the same from md_sim's
// GSD output and from a HOOMD-blue run, to compare the two codes.
#include <cmath>
#include <iostream>
#include <random>
#include <string>
#include <vector>

#include "box.hpp"
#include "forces.hpp"
#include "initialize.hpp"
#include "integrate.hpp"
#include "params.hpp"
#include "particles.hpp"

static int failures = 0;

static void check(bool ok, const std::string& what) {
    if (!ok) {
        std::cerr << "FAILED: " << what << "\n";
        ++failures;
    }
}

static double msd_exact(double t, double v0, double D_r) {
    const double x = D_r * t;
    return 2.0 * v0 * v0 / (D_r * D_r) * (x - 1.0 + std::exp(-x));
}

struct Curves {
    std::vector<double> t;      // lag time
    std::vector<double> msd;    // <|r(t0 + t) - r(t0)|^2>
    std::vector<double> corr;   // <cos(theta(t0 + t) - theta(t0))>
};

// Run N free active particles for num_timesteps steps, sampling every
// sample_every steps, and return MSD and orientation correlation for lags up
// to max_lag samples, averaged over particles and time origins.
static Curves run_free(const md::SimParams& p, int sample_every, int max_lag) {
    md::Box box(p.box_length(), p.box_length());
    md::ParticleData particles;
    md::initialize(particles, box, p);          // grid, random angles
    std::seed_seq seq{p.seed, 1ul};             // as md::Simulation
    std::mt19937_64 rng(seq);

    const int N = particles.N;
    const int samples = p.num_timesteps / sample_every + 1;
    // unwrapped positions and angles at every sample, [sample][particle]
    std::vector<std::vector<double>> ux(samples, std::vector<double>(N));
    std::vector<std::vector<double>> uy(samples, std::vector<double>(N));
    std::vector<std::vector<double>> th(samples, std::vector<double>(N));

    std::vector<double> x = particles.x, y = particles.y;   // unwrapped
    for (int i = 0; i < N; ++i) {
        particles.fx_wca[i] = 0.0;               // free particles: no WCA
        particles.fy_wca[i] = 0.0;
    }
    auto record = [&](int s) {
        ux[s] = x;
        uy[s] = y;
        th[s] = particles.theta;
    };
    record(0);

    for (int step = 1; step <= p.num_timesteps; ++step) {
        const std::vector<double> x_old = particles.x, y_old = particles.y;
        md::active_forces(particles, p.active_force());
        md::evolve_particles(particles, box, p, rng);
        for (int i = 0; i < N; ++i) {
            // the move is tiny, so the minimum image undoes any wrap
            double dx = particles.x[i] - x_old[i];
            double dy = particles.y[i] - y_old[i];
            box.min_vector_pbc(dx, dy);
            x[i] += dx;
            y[i] += dy;
        }
        if (step % sample_every == 0) {
            record(step / sample_every);
        }
    }

    Curves c;
    for (int lag = 1; lag <= max_lag; ++lag) {
        double sum_r2 = 0.0, sum_cos = 0.0;
        long count = 0;
        for (int s0 = 0; s0 + lag < samples; ++s0) {
            for (int i = 0; i < N; ++i) {
                const double dx = ux[s0 + lag][i] - ux[s0][i];
                const double dy = uy[s0 + lag][i] - uy[s0][i];
                sum_r2 += dx * dx + dy * dy;
                sum_cos += std::cos(th[s0 + lag][i] - th[s0][i]);
                ++count;
            }
        }
        c.t.push_back(lag * sample_every * p.dt);
        c.msd.push_back(sum_r2 / count);
        c.corr.push_back(sum_cos / count);
    }
    return c;
}

// One parameter set: compare at lags 0.1 .. 5 persistence times.
static void test_case(const std::string& name, md::SimParams p) {
    const double v0 = p.active_force() / p.gamma;
    const double tau_r = 1.0 / p.D_r;
    // sample every 0.1 tau_r; run 20 tau_r; lags up to 5 tau_r
    const int sample_every = static_cast<int>(std::lround(0.1 * tau_r / p.dt));
    p.num_timesteps = 200 * sample_every;
    const int max_lag = 50;
    const Curves c = run_free(p, sample_every, max_lag);

    // Tolerances: over 20 seeds, the MSD's relative error had a standard
    // deviation of at most 0.75% (at 5 tau_r; largest single error 2%) and
    // <cos dtheta> was off by at most 0.012. 6% and 0.03 leave a wide
    // margin while still catching a wrong speed (v0 off by 3% -> MSD off by
    // 6%) or a wrong D_r.
    const double tol_msd = 0.06, tol_corr = 0.03;
    std::cout << name << ": v0 = " << v0 << ", D_r = " << p.D_r
              << ", gamma = " << p.gamma << "\n"
              << "   t/tau_r   MSD      exact    rel.err   corr     exp(-D_r t)\n";
    for (int lag : {1, 2, 5, 10, 20, 30, 50}) {
        const double t = c.t[lag - 1];
        const double exact = msd_exact(t, v0, p.D_r);
        const double err = (c.msd[lag - 1] - exact) / exact;
        const double corr_exact = std::exp(-p.D_r * t);
        std::printf("   %6.2f  %8.4f %8.4f  %+7.4f  %7.4f  %7.4f\n",
                    t / tau_r, c.msd[lag - 1], exact, err, c.corr[lag - 1],
                    corr_exact);
        check(std::abs(err) < tol_msd,
              name + ": MSD at t = " + std::to_string(t) + " is " +
              std::to_string(c.msd[lag - 1]) + ", exact " +
              std::to_string(exact));
        check(std::abs(c.corr[lag - 1] - corr_exact) < tol_corr,
              name + ": <cos dtheta> at t = " + std::to_string(t) + " is " +
              std::to_string(c.corr[lag - 1]) + ", exact " +
              std::to_string(corr_exact));
    }

    // the two limits, from the same data
    // ballistic: MSD(0.1 tau_r) close to (v0 t)^2 (exact ratio 0.967)
    const double t1 = c.t[0];
    check(std::abs(c.msd[0] / (v0 * v0 * t1 * t1) - 0.967) < 0.06,
          name + ": short-time MSD is not ballistic");
    // diffusive: slope between 3 and 5 tau_r close to 4 D_eff
    const double slope = (c.msd[49] - c.msd[29]) / (c.t[49] - c.t[29]);
    const double four_D_eff = 2.0 * v0 * v0 / p.D_r;
    check(std::abs(slope / four_D_eff - 1.0) < 0.1,
          name + ": long-time slope " + std::to_string(slope) +
          ", expected 4 D_eff = " + std::to_string(four_D_eff));
}

int main() {
    md::SimParams p;
    p.N = 1024;        // 32 x 32 grid
    p.rho = 0.1;       // L = 101: particles cross the box edges (unwrapping)
    p.sigma = 1.0;
    p.epsilon = 0.0;   // not used here; md_sim runs free particles this way
    p.dt = 0.001;
    p.seed = 1;

    // same swim speed as the MIPS run (F_a = 2), but D_r = 1 so the test
    // covers several persistence times in a few seconds
    p.Pe = 2.0;
    p.D_r = 1.0;
    p.gamma = 1.0;
    test_case("Pe = 2, D_r = 1, gamma = 1", p);

    // other D_r and gamma: v0 = F_a / gamma = Pe D_r sigma = 2, tau_r = 2
    p.Pe = 4.0;
    p.D_r = 0.5;
    p.gamma = 2.0;
    p.seed = 2;
    test_case("Pe = 4, D_r = 0.5, gamma = 2", p);

    if (failures == 0) {
        std::cout << "free_particle_msd_unit_test: all checks passed\n";
    }
    return failures == 0 ? 0 : 1;
}
