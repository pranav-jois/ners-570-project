#pragma once

#include <string>
#include <vector>

namespace md {

// Trajectory file formats the writer can produce. Each one goes into its own
// sub-folder of the output directory:
//   xyz    -> <output_dir>/xyz/<name>.xyz          positions only
//   gsd    -> <output_dir>/gsd/<name>.gsd          HOOMD schema + log/ data
//   lammps -> <output_dir>/lammps/<name>.lammpstrj per-particle diagnostics
//             <output_dir>/lammps/<name>.thermo    whole-system values
enum class TrajFormat { xyz, gsd, lammps };

// "xyz", "gsd" or "lammps" (also the sub-folder name)
std::string format_name(TrajFormat format);

// Inverse of format_name. Also accepts "lammpstrj". Throws
// std::invalid_argument for anything else.
TrajFormat parse_format(const std::string& name);

// Parse a space- or comma-separated list such as "xyz, gsd lammps".
// Throws std::invalid_argument on an unknown name, a repeated name or an
// empty list.
std::vector<TrajFormat> parse_format_list(const std::string& list);

}  // namespace md
