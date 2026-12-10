#!/usr/bin/env python3
"""Render frames of an md_sim trajectory as black-and-white PNG images.

Reads any of the three output formats (picked by file extension):
    .xyz        positions only
    .gsd        HOOMD schema + log/particles/* (also works on HOOMD's own files;
                its LJ pair and Active forces/energies are read as wca_force,
                wca_energy and active_force)
    .lammpstrj  LAMMPS dump with any columns


Quantities (when the file has them):
    vectors  orientation velocity force wca_force active_force momentum
    scalars  speed theta energy wca_energy kinetic_energy virial mass diameter
    A vector name given to --color shades by its magnitude (|force| ...);
    <vector>_x / <vector>_y give one component. Raw LAMMPS column names and
    raw GSD log/particles/<name> names work too.

By default images go to a png/ folder next to the xyz/, gsd/ and lammps/
folders, named <name>_step<step>[_<color>][_arrows-<vector>].png.

Needs numpy and matplotlib (Pillow, which matplotlib installs, makes the PNG
single-channel greyscale).
"""

from __future__ import annotations

import argparse
import io
import math
import re
import struct
import sys
from dataclasses import dataclass, field
from pathlib import Path

import numpy as np

FORMAT_FOLDERS = {"xyz", "gsd", "lammps"}


# --------------------------------------------------------------------------
# Frame data
# --------------------------------------------------------------------------
@dataclass
class Frame:
    """One frame, independent of the file it came from."""

    step: int
    Lx: float
    Ly: float
    pos: np.ndarray                      # (N, 2)
    diameter: np.ndarray                 # (N,)
    scalars: dict = field(default_factory=dict)   # name -> (N,)
    vectors: dict = field(default_factory=dict)   # name -> (N, 2)
    source: str = ""

    @property
    def N(self) -> int:
        return len(self.pos)

    def quantities(self):
        """(scalar names, vector names) available for plotting."""
        scal = set(self.scalars)
        if "velocity" in self.vectors:
            scal.add("speed")
        return sorted(scal), sorted(self.vectors)

    def scalar(self, name: str):
        """Per-particle values for --color, and a label for the color bar."""
        if name in self.scalars:
            return self.scalars[name], name
        if name == "speed" and "velocity" in self.vectors:
            return np.hypot(*self.vectors["velocity"].T), "speed |v|"
        if name in self.vectors:
            return np.hypot(*self.vectors[name].T), f"|{name}|"
        m = re.fullmatch(r"(.+)_([xy])", name)
        if m and m.group(1) in self.vectors:
            col = 0 if m.group(2) == "x" else 1
            return self.vectors[m.group(1)][:, col], name
        raise KeyError(self._unknown(name, "quantity"))

    def vector(self, name: str):
        if name in self.vectors:
            return self.vectors[name]
        raise KeyError(self._unknown(name, "vector"))

    def _unknown(self, name, kind):
        scal, vec = self.quantities()
        msg = f"{self.source}: no {kind} '{name}' in this file."
        if not scal and not vec:
            return msg + " This file has positions only (xyz)."
        return (msg + f"\n  scalars: {' '.join(scal) or '-'}"
                f"\n  vectors: {' '.join(vec) or '-'}")


# --------------------------------------------------------------------------
# XYZ
# --------------------------------------------------------------------------
def _xyz_index(path):
    """Byte offset and step of every frame."""
    frames = []
    with open(path, "rb") as f:
        while True:
            offset = f.tell()
            line = f.readline()
            if not line.strip():
                break
            n = int(line)
            comment = f.readline().decode()
            m = re.search(r"Timestep=(\d+)", comment)
            frames.append((offset, int(m.group(1)) if m else len(frames)))
            for _ in range(n):
                f.readline()
    return frames


def _read_xyz(path, offset, step, default_diameter):
    with open(path, "rb") as f:
        f.seek(offset)
        n = int(f.readline())
        comment = f.readline().decode()
        rows = [f.readline().split() for _ in range(n)]
    pos = np.array([[float(r[1]), float(r[2])] for r in rows]).reshape(n, 2)

    m = re.search(r'Lattice="([^"]+)"', comment)
    if m:
        lat = [float(v) for v in m.group(1).split()]
        Lx, Ly = lat[0], lat[4]
    else:  # plain xyz: use the extent of the particles
        span = pos.max(axis=0) - pos.min(axis=0) + default_diameter
        Lx, Ly = float(span[0]), float(span[1])
        pos = pos - (pos.max(axis=0) + pos.min(axis=0)) / 2
    return Frame(step, Lx, Ly, pos, np.full(n, default_diameter),
                 source=str(path))


# --------------------------------------------------------------------------
# LAMMPS dump
# --------------------------------------------------------------------------
_LAMMPS_VECTORS = {
    "orientation": ("mux", "muy"),
    "velocity": ("vx", "vy"),
    "force": ("fx", "fy"),
    "wca_force": ("f_wca_x", "f_wca_y"),
    "active_force": ("f_act_x", "f_act_y"),
    "momentum": ("px", "py"),
}
_LAMMPS_SCALARS = {
    "theta": "theta",
    "energy": "etot",
    "wca_energy": "pe_wca",
    "kinetic_energy": "ke",
    "virial": "virial",
    "mass": "mass",
    "diameter": "diameter",
}


def _lammps_index(path):
    frames = []
    with open(path, "rb") as f:
        while True:
            offset = f.tell()
            line = f.readline()
            if not line:
                break
            if line.strip() != b"ITEM: TIMESTEP":
                raise ValueError(f"{path}: expected 'ITEM: TIMESTEP' at byte "
                                 f"{offset}, not a LAMMPS dump?")
            step = int(f.readline())
            f.readline()                     # ITEM: NUMBER OF ATOMS
            n = int(f.readline())
            for _ in range(4 + 1 + n):       # bounds header + 3 + ATOMS + rows
                f.readline()
            frames.append((offset, step))
    return frames


def _read_lammps(path, offset, default_diameter):
    with open(path, "rb") as f:
        f.seek(offset)
        f.readline()
        step = int(f.readline())
        f.readline()
        n = int(f.readline())
        f.readline()
        bounds = [[float(v) for v in f.readline().split()[:2]]
                  for _ in range(3)]
        cols = f.readline().decode().split()[2:]
        data = b"".join(f.readline() for _ in range(n))
    table = (np.loadtxt(io.BytesIO(data), ndmin=2) if n
             else np.zeros((0, len(cols))))
    c = {name: table[:, i] for i, name in enumerate(cols)}

    for xs, ys in (("x", "y"), ("xu", "yu"), ("xs", "ys")):
        if xs in c:
            pos = np.column_stack([c[xs], c[ys]])
            break
    else:
        raise ValueError(f"{path}: no x/y columns in '{' '.join(cols)}'")
    (xlo, xhi), (ylo, yhi) = bounds[0], bounds[1]
    Lx, Ly = xhi - xlo, yhi - ylo
    if xs == "xs":                            # scaled coordinates
        pos = pos * [Lx, Ly] + [xlo, ylo]
    pos = pos - [(xlo + xhi) / 2, (ylo + yhi) / 2]   # center box on 0

    fr = Frame(step, Lx, Ly, pos,
               c.get("diameter", np.full(n, default_diameter)),
               source=str(path))
    for name, (a, b) in _LAMMPS_VECTORS.items():
        if a in c and b in c:
            fr.vectors[name] = np.column_stack([c[a], c[b]])
    for name, col in _LAMMPS_SCALARS.items():
        if col in c:
            fr.scalars[name] = c[col]
    for col, vals in c.items():               # raw column names too
        if col not in ("x", "y", "z"):
            fr.scalars.setdefault(col, vals)
    return fr


# --------------------------------------------------------------------------
# GSD (version 1.x / 2.x file layout, read with numpy only)
# --------------------------------------------------------------------------
_GSD_TYPES = {1: "<u1", 2: "<u2", 3: "<u4", 4: "<u8", 5: "<i1", 6: "<i2",
              7: "<i4", 8: "<i8", 9: "<f4", 10: "<f8"}
_GSD_INDEX = np.dtype([("frame", "<u8"), ("N", "<u8"), ("location", "<i8"),
                       ("M", "<u4"), ("id", "<u2"), ("type", "u1"),
                       ("flags", "u1")])


class GsdFile:
    """Minimal GSD reader (https://gsd.readthedocs.io, file layout 2.0)."""

    def __init__(self, path):
        self.path = str(path)
        self._f = open(path, "rb")
        head = self._f.read(256)
        if len(head) < 256:
            raise ValueError(f"{path}: too small to be a GSD file")
        (magic, idx_loc, idx_alloc, nl_loc, nl_alloc, schema_ver, gsd_ver,
         _app, schema, _res) = struct.unpack("<QQQQQII64s64s80s", head)
        if magic != 0x65DF65DF65DF65DF:
            raise ValueError(f"{path}: not a GSD file")
        if gsd_ver >= (3 << 16):
            raise ValueError(f"{path}: unsupported GSD version")
        self.schema = schema.split(b"\0")[0].decode()

        self._f.seek(nl_loc)
        raw = self._f.read(nl_alloc * 64)
        self.names = []
        for name in raw.split(b"\0"):
            if not name:
                break
            self.names.append(name.decode())
        self._id = {n: i for i, n in enumerate(self.names)}

        self._f.seek(idx_loc)
        index = np.frombuffer(self._f.read(idx_alloc * _GSD_INDEX.itemsize),
                              dtype=_GSD_INDEX)
        used = np.nonzero(index["location"] == 0)[0]
        self.index = index[: used[0] if len(used) else len(index)]
        self.nframes = (int(self.index["frame"][-1]) + 1
                        if len(self.index) else 0)
        self._lookup = {(int(e["frame"]), int(e["id"])): e
                        for e in self.index}

    def has(self, frame, name):
        i = self._id.get(name)
        return i is not None and (frame, i) in self._lookup

    def read(self, frame, name, default=None):
        """Chunk data; like gsd.hoomd, falls back to frame 0 if missing."""
        i = self._id.get(name)
        e = None
        if i is not None:
            e = self._lookup.get((frame, i)) or self._lookup.get((0, i))
        if e is None:
            return default
        dtype = np.dtype(_GSD_TYPES[int(e["type"])])
        n, m = int(e["N"]), int(e["M"])
        self._f.seek(int(e["location"]))
        arr = np.frombuffer(self._f.read(n * m * dtype.itemsize), dtype=dtype)
        return arr.reshape(n, m) if m > 1 else arr

    def steps(self):
        return [int(self.read(k, "configuration/step", [k])[0])
                for k in range(self.nframes)]


# HOOMD-blue's default names for per-particle logged quantities (e.g.
# log/particles/md/pair/LJ/forces when added with logger.add) mapped to the
# md_sim names, so the same --color / --arrows options work on both files.
# hoomd/project.py logs under the md_sim names already; this is for files
# written with HOOMD's default names.
_HOOMD_ALIASES = [
    (re.compile(r"(^|/)pair/[^/]+/forces$"), "wca_force"),
    (re.compile(r"(^|/)pair/[^/]+/energies$"), "wca_energy"),
    (re.compile(r"(^|/)Active[^/]*/forces$"), "active_force"),
]


def _hoomd_alias(short):
    for pattern, alias in _HOOMD_ALIASES:
        if pattern.search(short):
            return alias
    return short


def _read_gsd(g: GsdFile, k, default_diameter):
    n = int(g.read(k, "particles/N", [0])[0])
    box = g.read(k, "configuration/box", np.array([1, 1, 0, 0, 0, 0]))
    pos = g.read(k, "particles/position", np.zeros((n, 3)))
    pos = np.asarray(pos, dtype=float).reshape(n, 3)[:, :2]
    diam = g.read(k, "particles/diameter")
    fr = Frame(int(g.read(k, "configuration/step", [k])[0]),
               float(box[0]), float(box[1]), pos,
               (np.asarray(diam, float) if diam is not None
                else np.full(n, default_diameter)),
               source=g.path)

    q = g.read(k, "particles/orientation")
    if q is not None and n:
        theta = 2.0 * np.arctan2(q[:, 3], q[:, 0])   # rotation about z
        fr.scalars["theta"] = theta
        fr.vectors["orientation"] = np.column_stack([np.cos(theta),
                                                     np.sin(theta)])
    v = g.read(k, "particles/velocity")
    if v is not None and n:
        fr.vectors["velocity"] = np.asarray(v, float)[:, :2]
    m = g.read(k, "particles/mass")
    if m is not None:
        fr.scalars["mass"] = np.asarray(m, float)
    if diam is not None:
        fr.scalars["diameter"] = fr.diameter

    # per-particle logged values: log/particles/<name>
    for name in g.names:
        if not name.startswith("log/particles/"):
            continue
        short = _hoomd_alias(name[len("log/particles/"):])
        val = g.read(k, name)
        if val is None or len(val) != n:
            continue
        val = np.asarray(val, float)
        if val.ndim == 2 and val.shape[1] >= 2:
            fr.vectors[short] = val[:, :2]
        elif val.ndim == 1:
            fr.scalars[short] = val
    # total force, if the file only has its parts (HOOMD-blue runs)
    if ("force" not in fr.vectors and "wca_force" in fr.vectors
            and "active_force" in fr.vectors):
        fr.vectors["force"] = fr.vectors["wca_force"] + fr.vectors["active_force"]
    if "velocity" in fr.vectors and "mass" in fr.scalars:
        fr.vectors.setdefault("momentum",
                              fr.vectors["velocity"] * fr.scalars["mass"][:, None])
    return fr


# --------------------------------------------------------------------------
# Opening files / picking frames
# --------------------------------------------------------------------------
class Trajectory:
    """Any of the three formats; frames by index or by step."""

    def __init__(self, path, default_diameter=1.0):
        self.path = Path(path)
        self.default_diameter = default_diameter
        ext = self.path.suffix.lower()
        if ext == ".gsd":
            self.kind = "gsd"
            self._gsd = GsdFile(self.path)
            self.steps = self._gsd.steps()
        elif ext == ".xyz":
            self.kind = "xyz"
            self._idx = _xyz_index(self.path)
            self.steps = [s for _, s in self._idx]
        elif ext in (".lammpstrj", ".dump", ".lammps"):
            self.kind = "lammps"
            self._idx = _lammps_index(self.path)
            self.steps = [s for _, s in self._idx]
        else:
            raise ValueError(f"{path}: unknown extension '{ext}' "
                             "(expected .xyz, .gsd or .lammpstrj)")

    def __len__(self):
        return len(self.steps)

    def index_of_step(self, step):
        try:
            return self.steps.index(step)
        except ValueError:
            raise KeyError(f"{self.path}: no frame at step {step}; steps go "
                           f"{self.steps[0]}..{self.steps[-1]}") from None

    def frame(self, k):
        if not -len(self) <= k < len(self):
            raise IndexError(f"{self.path}: frame {k} out of range "
                             f"({len(self)} frames)")
        k %= len(self)
        d = self.default_diameter
        if self.kind == "gsd":
            return _read_gsd(self._gsd, k, d)
        if self.kind == "xyz":
            off, step = self._idx[k]
            return _read_xyz(self.path, off, step, d)
        return _read_lammps(self.path, self._idx[k][0], d)


# --------------------------------------------------------------------------
# Drawing
# --------------------------------------------------------------------------
def _wrap(pos, Lx, Ly):
    out = pos.copy()
    out[:, 0] = (out[:, 0] + Lx / 2) % Lx - Lx / 2
    out[:, 1] = (out[:, 1] + Ly / 2) % Ly - Ly / 2
    return out


def _with_images(pos, diam, Lx, Ly, values=None):
    """Add periodic copies of disks that stick out of the box."""
    r = diam / 2
    P, D, V = [], [], []
    for sx in (-1, 0, 1):
        for sy in (-1, 0, 1):
            p = pos + [sx * Lx, sy * Ly]
            keep = ((np.abs(p[:, 0]) <= Lx / 2 + r) &
                    (np.abs(p[:, 1]) <= Ly / 2 + r))
            P.append(p[keep])
            D.append(diam[keep])
            if values is not None:
                V.append(values[keep])
    return (np.concatenate(P), np.concatenate(D),
            np.concatenate(V) if values is not None else None)


def _nice(x):
    """Round to 1, 2 or 5 x 10^k for the arrow key."""
    if x <= 0:
        return x
    e = math.floor(math.log10(x))
    for m in (5, 2, 1):
        if m * 10 ** e <= x:
            return m * 10 ** e
    return 10 ** e


def render(frame: Frame, out, color=None, arrows=None, unit_arrows=False,
           arrow_scale=None, cmap="gray_r", vmin=None, vmax=None, log=False,
           width=6.0, dpi=200, title=None):
    """Draw one frame to the PNG file `out`. Returns the output path."""
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    from matplotlib.collections import EllipseCollection
    from matplotlib.colors import LogNorm, Normalize
    from matplotlib.patches import Rectangle

    Lx, Ly = frame.Lx, frame.Ly
    pos = _wrap(frame.pos, Lx, Ly)
    d_mean = float(np.mean(frame.diameter)) if frame.N else 1.0

    values = label = None
    if color:
        values, label = frame.scalar(color)
        values = np.asarray(values, float)
        if color == "theta" and not log:   # an angle: fixed, full range
            vmin = -math.pi if vmin is None else vmin
            vmax = math.pi if vmax is None else vmax
            values = np.remainder(values + math.pi, 2 * math.pi) - math.pi

    vec = None
    if arrows:
        vec = np.asarray(frame.vector(arrows), float)

    fig_w = width + (1.1 if color else 0.0)
    fig_h = width * Ly / Lx + 0.5
    fig, ax = plt.subplots(figsize=(fig_w, fig_h), dpi=dpi)
    ax.set_aspect("equal")
    ax.set_xlim(-Lx / 2, Lx / 2)
    ax.set_ylim(-Ly / 2, Ly / 2)
    ax.set_xlabel("x")
    ax.set_ylabel("y")

    # line widths scale with how big one particle is on the page
    pts_per_unit = width * 72 / Lx
    edge_lw = max(0.05, min(0.6, 0.06 * d_mean * pts_per_unit))

    P, D, V = _with_images(pos, frame.diameter, Lx, Ly, values)
    disks = EllipseCollection(D, D, np.zeros(len(D)), units="xy", offsets=P,
                              offset_transform=ax.transData,
                              edgecolors="black", linewidths=edge_lw)
    if color:
        finite = V[np.isfinite(V)]
        if log:
            pos_vals = finite[finite > 0]
            if not len(pos_vals):
                print(f"note: '{color}' has no positive values in step "
                      f"{frame.step}; a log scale shows nothing",
                      file=sys.stderr)
            lo = vmin if vmin is not None else (pos_vals.min() if len(pos_vals) else 1e-12)
            hi = vmax if vmax is not None else (pos_vals.max() if len(pos_vals) else 1.0)
            norm = LogNorm(lo, max(hi, lo * 10 if hi <= lo else hi), clip=True)
            V = np.where(V > 0, V, lo)
        else:
            lo = vmin if vmin is not None else (finite.min() if len(finite) else 0.0)
            hi = vmax if vmax is not None else (finite.max() if len(finite) else 1.0)
            # all the same value, up to round-off (|F_a| = hypot(x, y) can
            # differ by an ulp between particles, and between platforms'
            # libm): one shade, and keep the bar readable
            if hi - lo <= 1e-9 * max(abs(lo), abs(hi)):
                mid = 0.5 * (lo + hi)
                # the value sits on a colormap bin edge (0.5), so draw every
                # disk with exactly one value rather than mid +- 1 ulp
                V = np.where(np.isfinite(V), mid, V)
                lo, hi = mid - 0.5 * max(abs(mid), 1e-12), mid + 0.5 * max(abs(mid), 1e-12)
            norm = Normalize(lo, hi, clip=True)
        disks.set_array(V)
        disks.set_cmap(cmap)
        disks.set_norm(norm)
    else:
        # lighter disks when arrows have to show on top
        disks.set_facecolor("0.85" if arrows else "0.55")
    ax.add_collection(disks)
    ax.add_patch(Rectangle((-Lx / 2, -Ly / 2), Lx, Ly, fill=False,
                           edgecolor="black", linewidth=0.8, zorder=3))

    if color:
        cb = fig.colorbar(disks, ax=ax, fraction=0.046, pad=0.03)
        cb.set_label(label)

    if vec is not None and frame.N:
        mag = np.hypot(vec[:, 0], vec[:, 1])
        capped = 0
        key_value = None
        if unit_arrows:
            with np.errstate(invalid="ignore", divide="ignore"):
                uv = np.where(mag[:, None] > 0, vec / mag[:, None], 0.0)
            uv = uv * 0.8 * d_mean
        else:
            if arrow_scale is None:
                # robust: the 95th-percentile arrow is 1.5 diameters long, so
                # one extreme particle does not shrink every other arrow
                ref = np.percentile(mag[mag > 0], 95) if np.any(mag > 0) else 0.0
                arrow_scale = 1.5 * d_mean / ref if ref > 0 else 0.0
            uv = vec * arrow_scale
            # cap the few outliers at 3 diameters (shading still shows them)
            length = mag * arrow_scale
            cap = 3.0 * d_mean
            over = length > cap
            capped = int(over.sum())
            if capped:
                uv[over] *= (cap / length[over])[:, None]
            if arrow_scale > 0:
                key_value = _nice(1.5 * d_mean / arrow_scale)
        # arrows shorter than 5% of a diameter would only be specks
        tiny = np.hypot(uv[:, 0], uv[:, 1]) < 0.05 * d_mean
        uv[tiny] = 0.0
        if mag.max() == 0:
            print(f"note: '{arrows}' is zero for every particle in step "
                  f"{frame.step}; no arrows drawn", file=sys.stderr)
        show = ~tiny
        q = ax.quiver(pos[show, 0], pos[show, 1], uv[show, 0], uv[show, 1],
                      angles="xy", scale_units="xy", scale=1.0, units="xy",
                      width=0.12 * d_mean, headwidth=3.0, headlength=3.5,
                      headaxislength=3.0, pivot="tail", color="black",
                      edgecolor="white", linewidth=0.35 * edge_lw / 0.3,
                      zorder=4)
        if key_value and show.any():
            text = f"{arrows} = {key_value:g}"
            if capped:
                text += f"   ({capped} longer arrows capped)"
            # below the x-axis label (a fixed ~42 pt down), right-aligned
            ax_h_pts = ax.get_position().height * fig_h * 72
            ax.quiverkey(q, 1.0, -42.0 / ax_h_pts, key_value * arrow_scale, text,
                         labelpos="W", coordinates="axes", color="black",
                         fontproperties={"size": 8})

    if title is None:
        parts = [f"{Path(frame.source).name}", f"step {frame.step}",
                 f"N = {frame.N}"]
        if color:
            parts.append(f"shade: {label}")
        if arrows:
            parts.append(f"arrows: {arrows}" + (" (direction)" if unit_arrows else ""))
        title = "   ".join(parts)
    if title:
        ax.set_title(title, fontsize=8, loc="left")

    out = Path(out)
    out.parent.mkdir(parents=True, exist_ok=True)
    buf = io.BytesIO()
    fig.savefig(buf, format="png", dpi=dpi, bbox_inches="tight",
                facecolor="white")
    plt.close(fig)
    try:   # store as true single-channel greyscale
        from PIL import Image
        buf.seek(0)
        Image.open(buf).convert("L").save(out, optimize=True)
    except ImportError:
        out.write_bytes(buf.getvalue())
    return out


# --------------------------------------------------------------------------
# Command line
# --------------------------------------------------------------------------
def default_out(path: Path, step, color, arrows, unit_arrows):
    folder = path.parent
    base = folder.parent if folder.name in FORMAT_FOLDERS else folder
    name = f"{path.stem}_{path.suffix.lstrip('.')}_step{step}"
    if color:
        name += f"_{color}"
    if arrows:
        name += f"_arrows-{arrows}" + ("-dir" if unit_arrows else "")
    return base / "png" / f"{name}.png"


def main(argv=None):
    ap = argparse.ArgumentParser(
        description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("file", help="trajectory: .xyz, .gsd or .lammpstrj")
    which = ap.add_mutually_exclusive_group()
    which.add_argument("--frame", type=int, nargs="+", metavar="K",
                       help="frame index/indices, negative counts from the "
                            "end (default: -1, the last frame)")
    which.add_argument("--step", type=int, nargs="+", metavar="S",
                       help="frame(s) by timestep")
    which.add_argument("--all", action="store_true", help="every frame")
    ap.add_argument("--every", type=int, default=1, metavar="K",
                    help="with --all: only every K-th frame")
    ap.add_argument("--color", metavar="Q",
                    help="shade particles by this quantity (see --list)")
    ap.add_argument("--arrows", metavar="V",
                    help="draw this vector quantity as arrows (see --list)")
    ap.add_argument("--unit-arrows", action="store_true",
                    help="all arrows the same length: direction only")
    ap.add_argument("--arrow-scale", type=float, metavar="X",
                    help="arrow length per unit of the quantity, in box "
                         "units (default: the 95th-percentile arrow is 1.5 "
                         "diameters; arrows over 3 diameters are capped). "
                         "Fix it to compare frames.")
    ap.add_argument("--cmap", default="gray_r", choices=["gray_r", "gray", "Greys", "binary"],
                    help="greyscale map; gray_r = high values dark (default)")
    ap.add_argument("--vmin", type=float, help="color bar lower limit")
    ap.add_argument("--vmax", type=float, help="color bar upper limit")
    ap.add_argument("--log", action="store_true", help="log color scale")
    ap.add_argument("--diameter", type=float, default=1.0,
                    help="particle diameter when the file has none "
                         "(xyz, plain LAMMPS); default 1")
    ap.add_argument("--width", type=float, default=6.0,
                    help="plot width in inches (default 6)")
    ap.add_argument("--dpi", type=int, default=200)
    ap.add_argument("--title", help="title text ('' for none)")
    ap.add_argument("--out", metavar="PNG",
                    help="output file; may contain {step} and {frame}, e.g. "
                         "movie/f_{frame:04d}.png. Default: png/ folder next "
                         "to the format folders")
    ap.add_argument("--list", action="store_true",
                    help="print frames and plottable quantities, then exit")
    args = ap.parse_args(argv)

    try:
        traj = Trajectory(args.file, default_diameter=args.diameter)
        if len(traj) == 0:
            raise ValueError(f"{args.file}: no frames")

        if args.list:
            fr = traj.frame(0)
            scal, vec = fr.quantities()
            print(f"{args.file}: {traj.kind}, {len(traj)} frames, "
                  f"steps {traj.steps[0]}..{traj.steps[-1]}, N = {fr.N}, "
                  f"box {fr.Lx:g} x {fr.Ly:g}")
            print(f"  --color : {' '.join(scal + [v for v in vec if v not in scal]) or '(positions only)'}")
            print(f"  --arrows: {' '.join(vec) or '(none)'}")
            return 0

        if args.all:
            ks = list(range(0, len(traj), max(1, args.every)))
        elif args.step:
            ks = [traj.index_of_step(s) for s in args.step]
        else:
            ks = args.frame or [-1]
        ks = [k % len(traj) if -len(traj) <= k < len(traj) else k for k in ks]

        if args.out and len(ks) > 1 and "{" not in args.out:
            raise ValueError("--out needs {step} or {frame} in the name when "
                             "rendering more than one frame")

        for k in ks:
            fr = traj.frame(k)
            out = (args.out.format(step=fr.step, frame=k) if args.out else
                   default_out(traj.path, fr.step, args.color, args.arrows,
                               args.unit_arrows))
            render(fr, out, color=args.color, arrows=args.arrows,
                   unit_arrows=args.unit_arrows, arrow_scale=args.arrow_scale,
                   cmap=args.cmap, vmin=args.vmin, vmax=args.vmax,
                   log=args.log, width=args.width, dpi=args.dpi,
                   title=args.title)
            print(out)
    except (KeyError, IndexError, ValueError, OSError) as e:
        msg = e.args[0] if isinstance(e, KeyError) and e.args else e
        print(f"error: {msg}", file=sys.stderr)
        return 1
    return 0


if __name__ == "__main__":
    sys.exit(main())
