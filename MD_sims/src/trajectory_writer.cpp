#include "trajectory_writer.hpp"

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <filesystem>
#include <iomanip>
#include <numeric>
#include <stdexcept>

#include "observables.hpp"

namespace md {

namespace fs = std::filesystem;

namespace {

constexpr int kPrecision = 10;  // significant digits in the text formats

// Every chunk name the GSD file may contain. The order fixes the chunk ids.
const std::vector<std::string>& gsd_chunk_names() {
    static const std::vector<std::string> names = {
        // HOOMD schema
        "configuration/step",
        "configuration/dimensions",
        "configuration/box",
        "particles/N",
        "particles/types",
        "particles/typeid",
        "particles/mass",
        "particles/diameter",
        "particles/moment_inertia",
        "particles/position",
        "particles/orientation",
        "particles/velocity",
        // per-particle diagnostics (frame.log["particles/..."] in gsd.hoomd)
        "log/particles/tag",
        "log/particles/theta",
        "log/particles/momentum",
        "log/particles/force",
        "log/particles/wca_force",
        "log/particles/active_force",
        "log/particles/wca_energy",
        "log/particles/kinetic_energy",
        "log/particles/energy",
        "log/particles/virial",
        // whole-system values
        "log/time",
        "log/potential_energy",
        "log/kinetic_energy",
        "log/total_energy",
        "log/momentum",
        "log/net_force",
        "log/net_wca_force",
        "log/mean_active_force",
        "log/polar_order",
        "log/virial_pressure",
    };
    return names;
}

std::string extension(TrajFormat f) {
    switch (f) {
        case TrajFormat::xyz:
            return ".xyz";
        case TrajFormat::gsd:
            return ".gsd";
        case TrajFormat::lammps:
            return ".lammpstrj";
    }
    return "";
}

// Particle indices sorted by tag, so xyz/gsd rows (which carry no id) always
// list the same particle in the same row even if the arrays get reordered.
std::vector<int> tag_order(const ParticleData& p) {
    std::vector<int> order(p.N);
    std::iota(order.begin(), order.end(), 0);
    std::stable_sort(order.begin(), order.end(),
                     [&](int a, int b) { return p.tag[a] < p.tag[b]; });
    return order;
}

void open_text(std::ofstream& out, const std::string& path) {
    out.open(path);
    if (!out) throw std::runtime_error("cannot open output file: " + path);
    out << std::setprecision(kPrecision);
}

}  // namespace

TrajectoryWriter::TrajectoryWriter(const WriterOptions& options)
    : opts_(options) {
    if (opts_.formats.empty()) {
        throw std::invalid_argument("TrajectoryWriter: no output formats");
    }
    if (!fs::is_directory(opts_.output_dir)) {
        throw std::runtime_error("output directory does not exist: " +
                                 opts_.output_dir);
    }

    for (const TrajFormat f : opts_.formats) {
        const fs::path dir = fs::path(opts_.output_dir) / format_name(f);
        std::error_code ec;
        fs::create_directories(dir, ec);
        if (ec) {
            throw std::runtime_error("cannot create output folder " +
                                     dir.string() + ": " + ec.message());
        }

        switch (f) {
            case TrajFormat::xyz:
                open_text(xyz_, path(f));
                break;
            case TrajFormat::lammps:
                open_text(lammps_, path(f));
                open_text(thermo_, thermo_path());
                thermo_ << "# step time N Lx Ly potential_energy "
                           "kinetic_energy total_energy px py net_wca_fx "
                           "net_wca_fy net_fx net_fy mean_active_force "
                           "polar_order virial_pressure\n";
                thermo_.flush();
                break;
            case TrajFormat::gsd:
                gsd_ = std::make_unique<GsdWriter>(
                    path(f), "MD_sims", "hoomd", gsd_make_version(1, 4),
                    gsd_chunk_names());
                break;
        }
    }
}

std::string TrajectoryWriter::path(TrajFormat format) const {
    return (fs::path(opts_.output_dir) / format_name(format) /
            (opts_.name + extension(format)))
        .string();
}

std::string TrajectoryWriter::thermo_path() const {
    return (fs::path(opts_.output_dir) / format_name(TrajFormat::lammps) /
            (opts_.name + ".thermo"))
        .string();
}

bool TrajectoryWriter::enabled(TrajFormat format) const {
    return std::find(opts_.formats.begin(), opts_.formats.end(), format) !=
           opts_.formats.end();
}

void TrajectoryWriter::write(const ParticleData& particles, const Box& box,
                             int step, TrajFormat format) {
    if (!enabled(format)) {
        throw std::logic_error("TrajectoryWriter: format '" +
                               format_name(format) +
                               "' was not enabled for this writer");
    }
    switch (format) {
        case TrajFormat::xyz:
            write_xyz(particles, box, step);
            break;
        case TrajFormat::gsd:
            write_gsd(particles, box, step);
            break;
        case TrajFormat::lammps:
            write_lammps(particles, box, step);
            break;
    }
}

// ---------------------------------------------------------------- xyz
void TrajectoryWriter::write_xyz(const ParticleData& p, const Box& box,
                                 int step) {
    xyz_ << p.N << '\n';
    xyz_ << "Lattice=\"" << box.Lx << " 0 0 0 " << box.Ly << " 0 0 0 1\" "
         << "Origin=\"" << -0.5 * box.Lx << ' ' << -0.5 * box.Ly
         << " -0.5\" pbc=\"T T F\" Properties=species:S:1:pos:R:3 "
         << "Timestep=" << step << '\n';
    for (const int i : tag_order(p)) {
        xyz_ << "A " << p.x[i] << ' ' << p.y[i] << " 0\n";
    }
    xyz_.flush();
}

// ---------------------------------------------------------------- lammps
void TrajectoryWriter::write_lammps(const ParticleData& p, const Box& box,
                                    int step) {
    const double m = opts_.mass;
    const double inertia = disk_moment_of_inertia(m, opts_.diameter);

    lammps_ << "ITEM: TIMESTEP\n" << step << '\n';
    lammps_ << "ITEM: NUMBER OF ATOMS\n" << p.N << '\n';
    lammps_ << "ITEM: BOX BOUNDS pp pp pp\n";
    lammps_ << -box.Lx / 2 << ' ' << box.Lx / 2 << '\n';
    lammps_ << -box.Ly / 2 << ' ' << box.Ly / 2 << '\n';
    lammps_ << "-0.5 0.5\n";
    lammps_ << "ITEM: ATOMS id type x y z mux muy muz theta vx vy vz px py pz "
               "fx fy fz f_wca_x f_wca_y f_act_x f_act_y f_act pe_wca ke "
               "etot virial mass diameter inertia\n";

    for (int i = 0; i < p.N; i++) {
        const double ux = std::cos(p.theta[i]);
        const double uy = std::sin(p.theta[i]);
        const double ke = 0.5 * m * (p.vx[i] * p.vx[i] + p.vy[i] * p.vy[i]);
        lammps_ << p.tag[i] << " 1 "
                << p.x[i] << ' ' << p.y[i] << " 0 "
                << ux << ' ' << uy << " 0 " << p.theta[i] << ' '
                << p.vx[i] << ' ' << p.vy[i] << " 0 "
                << m * p.vx[i] << ' ' << m * p.vy[i] << " 0 "
                << p.fx_wca[i] + p.fax[i] << ' ' << p.fy_wca[i] + p.fay[i] << " 0 "
                << p.fx_wca[i] << ' ' << p.fy_wca[i] << ' '
                << p.fax[i] << ' ' << p.fay[i] << ' '
                << std::hypot(p.fax[i], p.fay[i]) << ' '
                << p.energy[i] << ' ' << ke << ' ' << p.energy[i] + ke << ' '
                << p.virial[i] << ' ' << m << ' ' << opts_.diameter << ' '
                << inertia << '\n';
    }
    lammps_.flush();

    const Thermo t = compute_thermo(p, box, m);
    thermo_ << step << ' ' << step * opts_.dt << ' ' << p.N << ' ' << box.Lx
            << ' ' << box.Ly << ' ' << t.potential_energy << ' '
            << t.kinetic_energy << ' ' << t.total_energy << ' ' << t.px << ' '
            << t.py << ' ' << t.net_wca_fx << ' ' << t.net_wca_fy << ' '
            << t.net_fx << ' ' << t.net_fy << ' ' << t.mean_active_force
            << ' ' << t.polar_order << ' ' << t.virial_pressure << '\n';
    thermo_.flush();
}

// ---------------------------------------------------------------- gsd
void TrajectoryWriter::write_gsd(const ParticleData& p, const Box& box,
                                 int step) {
    const std::size_t n = static_cast<std::size_t>(p.N);
    const double m = opts_.mass;
    const std::vector<int> order = tag_order(p);

    // HOOMD schema values are single precision
    std::vector<float> position(3 * n), orientation(4 * n), velocity(3 * n),
        mass(n, static_cast<float>(m)),
        diameter(n, static_cast<float>(opts_.diameter)), inertia(3 * n, 0.0f);
    std::vector<std::uint32_t> typeid_(n, 0);

    // diagnostics in double precision
    std::vector<std::int32_t> tag(n);
    std::vector<double> theta(n), momentum(3 * n, 0.0), force(3 * n, 0.0),
        wca_force(3 * n, 0.0), active_force(3 * n, 0.0), wca_energy(n),
        kinetic(n), energy(n), virial(n);

    const float izz =
        static_cast<float>(disk_moment_of_inertia(m, opts_.diameter));

    for (std::size_t row = 0; row < n; row++) {
        const int i = order[row];
        position[3 * row + 0] = static_cast<float>(p.x[i]);
        position[3 * row + 1] = static_cast<float>(p.y[i]);
        position[3 * row + 2] = 0.0f;

        // rotation by theta about z: q = (cos(theta/2), 0, 0, sin(theta/2))
        orientation[4 * row + 0] = static_cast<float>(std::cos(0.5 * p.theta[i]));
        orientation[4 * row + 1] = 0.0f;
        orientation[4 * row + 2] = 0.0f;
        orientation[4 * row + 3] = static_cast<float>(std::sin(0.5 * p.theta[i]));

        velocity[3 * row + 0] = static_cast<float>(p.vx[i]);
        velocity[3 * row + 1] = static_cast<float>(p.vy[i]);
        velocity[3 * row + 2] = 0.0f;

        // a disk only rotates in-plane: inertia about z only
        inertia[3 * row + 2] = izz;

        tag[row] = p.tag[i];
        theta[row] = p.theta[i];
        momentum[3 * row + 0] = m * p.vx[i];
        momentum[3 * row + 1] = m * p.vy[i];
        force[3 * row + 0] = p.fx_wca[i] + p.fax[i];
        force[3 * row + 1] = p.fy_wca[i] + p.fay[i];
        wca_force[3 * row + 0] = p.fx_wca[i];
        wca_force[3 * row + 1] = p.fy_wca[i];
        active_force[3 * row + 0] = p.fax[i];
        active_force[3 * row + 1] = p.fay[i];
        wca_energy[row] = p.energy[i];
        kinetic[row] = 0.5 * m * (p.vx[i] * p.vx[i] + p.vy[i] * p.vy[i]);
        energy[row] = wca_energy[row] + kinetic[row];
        virial[row] = p.virial[i];
    }

    const std::uint64_t step64 = static_cast<std::uint64_t>(step);
    const std::uint8_t dims = 2;
    const float box6[6] = {static_cast<float>(box.Lx),
                           static_cast<float>(box.Ly), 0.0f, 0.0f, 0.0f, 0.0f};
    const std::uint32_t n32 = static_cast<std::uint32_t>(n);
    const char types[2] = {'A', '\0'};

    GsdWriter& g = *gsd_;
    g.write_chunk("configuration/step", GsdType::uint64, 1, 1, &step64);
    g.write_chunk("configuration/dimensions", GsdType::uint8, 1, 1, &dims);
    g.write_chunk("configuration/box", GsdType::float32, 6, 1, box6);
    g.write_chunk("particles/N", GsdType::uint32, 1, 1, &n32);
    g.write_chunk("particles/types", GsdType::int8, 1, 2, types);
    g.write_chunk("particles/typeid", GsdType::uint32, n, 1, typeid_.data());
    g.write_chunk("particles/mass", GsdType::float32, n, 1, mass.data());
    g.write_chunk("particles/diameter", GsdType::float32, n, 1,
                  diameter.data());
    g.write_chunk("particles/moment_inertia", GsdType::float32, n, 3,
                  inertia.data());
    g.write_chunk("particles/position", GsdType::float32, n, 3,
                  position.data());
    g.write_chunk("particles/orientation", GsdType::float32, n, 4,
                  orientation.data());
    g.write_chunk("particles/velocity", GsdType::float32, n, 3,
                  velocity.data());

    g.write_chunk("log/particles/tag", GsdType::int32, n, 1, tag.data());
    g.write_chunk("log/particles/theta", GsdType::float64, n, 1, theta.data());
    g.write_chunk("log/particles/momentum", GsdType::float64, n, 3,
                  momentum.data());
    g.write_chunk("log/particles/force", GsdType::float64, n, 3, force.data());
    g.write_chunk("log/particles/wca_force", GsdType::float64, n, 3,
                  wca_force.data());
    g.write_chunk("log/particles/active_force", GsdType::float64, n, 3,
                  active_force.data());
    g.write_chunk("log/particles/wca_energy", GsdType::float64, n, 1,
                  wca_energy.data());
    g.write_chunk("log/particles/kinetic_energy", GsdType::float64, n, 1,
                  kinetic.data());
    g.write_chunk("log/particles/energy", GsdType::float64, n, 1,
                  energy.data());
    g.write_chunk("log/particles/virial", GsdType::float64, n, 1,
                  virial.data());

    const Thermo t = compute_thermo(p, box, m);
    const double time = step * opts_.dt;
    const double mom[3] = {t.px, t.py, 0.0};
    const double net_f[3] = {t.net_fx, t.net_fy, 0.0};
    const double net_wca[3] = {t.net_wca_fx, t.net_wca_fy, 0.0};
    g.write_chunk("log/time", GsdType::float64, 1, 1, &time);
    g.write_chunk("log/potential_energy", GsdType::float64, 1, 1,
                  &t.potential_energy);
    g.write_chunk("log/kinetic_energy", GsdType::float64, 1, 1,
                  &t.kinetic_energy);
    g.write_chunk("log/total_energy", GsdType::float64, 1, 1,
                  &t.total_energy);
    g.write_chunk("log/momentum", GsdType::float64, 1, 3, mom);
    g.write_chunk("log/net_force", GsdType::float64, 1, 3, net_f);
    g.write_chunk("log/net_wca_force", GsdType::float64, 1, 3, net_wca);
    g.write_chunk("log/mean_active_force", GsdType::float64, 1, 1,
                  &t.mean_active_force);
    g.write_chunk("log/polar_order", GsdType::float64, 1, 1, &t.polar_order);
    g.write_chunk("log/virial_pressure", GsdType::float64, 1, 1,
                  &t.virial_pressure);
    g.end_frame();
}

}  // namespace md
