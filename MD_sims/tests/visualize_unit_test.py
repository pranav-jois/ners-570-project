#!/usr/bin/env python3
"""Unit tests for tools/render_frame.py, using the example trajectories in
data/visualize/ (one per format: xyz, gsd, lammpstrj; see README.txt there).

Checks that:
  * each file type opens and reads the known values (N, steps, box, |F_a|)
  * the three files give the same frame (positions, box, diagnostics)
  * PNGs can be made from each file type: positions only, shaded with a
    greyscale color bar, with arrows, and both; by --frame, --step and --all
  * the images are greyscale, not blank, and change when they should
    (arrows on/off, a different quantity, a different frame)
  * the same frame drawn from the three files gives the same picture
  * things that cannot be drawn give a clear error

Run:  python3 MD_sims/tests/visualize_unit_test.py      (or through ctest)
Needs numpy and matplotlib. Images are written to a temporary folder only.
"""

import copy
import shutil
import subprocess
import sys
import tempfile
import unittest
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
DATA = HERE / "data" / "visualize"
TOOL = HERE.parents[1] / "tools" / "render_frame.py"
sys.path.insert(0, str(TOOL.parent))
import render_frame as rf  # noqa: E402

try:
    from PIL import Image
except ImportError:  # matplotlib normally installs Pillow
    Image = None

# Known contents of the example files (see data/visualize/README.txt)
N = 64
STEPS = [0, 100, 200]
BOX = 10.0
ACTIVE_FORCE = 2.0  # Pe * D_r * gamma * sigma = 20 * 0.1 * 1 * 1
DIAMETER = 1.0
MASS = 1.0

FILES = {
    "xyz": "xyz/traj.xyz",
    "gsd": "gsd/traj.gsd",
    "lammps": "lammps/traj.lammpstrj",
}
RICH = ("gsd", "lammps")  # formats with more than positions
VECTORS = ("orientation", "velocity", "force", "wca_force", "active_force",
           "momentum")
SCALARS = ("speed", "theta", "energy", "wca_energy", "kinetic_energy",
           "virial", "mass", "diameter")


def load_png(path):
    """Greyscale pixels as a 2-D uint8 array."""
    if Image is None:
        import matplotlib.image as mpimg
        a = mpimg.imread(path)
        a = a[..., :3].mean(axis=-1) if a.ndim == 3 else a
        return (a * 255).astype(np.uint8)
    img = Image.open(path)
    assert img.mode == "L", f"{path} is {img.mode}, not greyscale"
    return np.asarray(img)


class VisualizeTestCase(unittest.TestCase):
    """Copies the example files to a temporary folder for each test class."""

    @classmethod
    def setUpClass(cls):
        cls._tmp = tempfile.TemporaryDirectory()
        cls.tmp = Path(cls._tmp.name)
        cls.data = cls.tmp / "run"
        shutil.copytree(DATA, cls.data,
                        ignore=shutil.ignore_patterns("*.cpp", "*.txt"))
        cls.traj = {k: rf.Trajectory(cls.data / v) for k, v in FILES.items()}

    @classmethod
    def tearDownClass(cls):
        cls._tmp.cleanup()

    def path(self, fmt):
        return self.data / FILES[fmt]

    def out(self, name):
        return self.tmp / "png" / f"{self._testMethodName}_{name}.png"

    def assert_good_png(self, path, what=""):
        """Written, greyscale, has both dark and light pixels."""
        path = Path(path)
        self.assertTrue(path.is_file(), f"{what}: {path} not written")
        px = load_png(path)
        self.assertGreater(px.shape[0], 100, f"{what}: image too small")
        self.assertLess(px.min(), 64, f"{what}: nothing dark drawn")
        self.assertGreater(px.max(), 192, f"{what}: no light background")
        return px

    def cli(self, *args):
        return subprocess.run(
            [sys.executable, str(TOOL), *map(str, args)],
            capture_output=True, text=True, cwd=self.tmp)


# ---------------------------------------------------------------- reading
class TestReadEachFormat(VisualizeTestCase):

    def test_opens_with_known_frames(self):
        for fmt, traj in self.traj.items():
            with self.subTest(fmt=fmt):
                self.assertEqual(traj.kind, fmt)
                self.assertEqual(len(traj), 3)
                self.assertEqual(traj.steps, STEPS)
                for k in range(3):
                    fr = traj.frame(k)
                    self.assertEqual(fr.N, N)
                    self.assertEqual(fr.step, STEPS[k])
                    self.assertAlmostEqual(fr.Lx, BOX, places=5)
                    self.assertAlmostEqual(fr.Ly, BOX, places=5)
                    self.assertTrue(np.all(np.abs(fr.pos) <= BOX / 2 + 1e-6),
                                    "positions inside the box")
                    np.testing.assert_allclose(fr.diameter, DIAMETER)

    def test_frame_selection(self):
        for fmt, traj in self.traj.items():
            with self.subTest(fmt=fmt):
                self.assertEqual(traj.frame(-1).step, 200)
                self.assertEqual(traj.frame(-3).step, 0)
                self.assertEqual(traj.index_of_step(100), 1)
                with self.assertRaises(IndexError):
                    traj.frame(3)
                with self.assertRaises(KeyError):
                    traj.index_of_step(50)

    def test_available_quantities(self):
        scal, vec = self.traj["xyz"].frame(0).quantities()
        self.assertEqual((scal, vec), ([], []), "xyz is positions only")
        for fmt in RICH:
            with self.subTest(fmt=fmt):
                scal, vec = self.traj[fmt].frame(0).quantities()
                for v in VECTORS:
                    self.assertIn(v, vec)
                for s in SCALARS:
                    self.assertIn(s, scal)

    def test_active_force_is_pe_dr_gamma_sigma(self):
        for fmt in RICH:
            for k in range(3):
                with self.subTest(fmt=fmt, frame=k):
                    fr = self.traj[fmt].frame(k)
                    fa = fr.vector("active_force")
                    np.testing.assert_allclose(np.hypot(*fa.T), ACTIVE_FORCE,
                                               rtol=1e-8)
                    # along the orientation
                    np.testing.assert_allclose(
                        fa, ACTIVE_FORCE * fr.vector("orientation"),
                        rtol=1e-5, atol=1e-6)

    def test_consistent_physics(self):
        for fmt in RICH:
            with self.subTest(fmt=fmt):
                fr = self.traj[fmt].frame(-1)
                np.testing.assert_allclose(
                    fr.vector("force"),
                    fr.vector("wca_force") + fr.vector("active_force"),
                    rtol=1e-6, atol=1e-6)
                np.testing.assert_allclose(fr.vector("momentum"),
                                           MASS * fr.vector("velocity"),
                                           rtol=1e-5, atol=1e-5)
                np.testing.assert_allclose(
                    fr.scalar("energy")[0],
                    fr.scalar("wca_energy")[0] + fr.scalar("kinetic_energy")[0],
                    rtol=1e-6)
                self.assertGreater(fr.scalar("wca_energy")[0].max(), 0.0,
                                   "the example has overlapping neighbours")

    def test_three_files_hold_the_same_frames(self):
        for k in range(3):
            with self.subTest(frame=k):
                fx = self.traj["xyz"].frame(k)
                fg = self.traj["gsd"].frame(k)
                fl = self.traj["lammps"].frame(k)
                # lammps rows carry ids; xyz and gsd rows are in tag order
                order = np.argsort(fl.scalars["id"])
                np.testing.assert_allclose(fx.pos, fl.pos[order], atol=1e-8)
                np.testing.assert_allclose(fg.pos, fl.pos[order], atol=1e-5)
                for v in VECTORS:
                    np.testing.assert_allclose(
                        fg.vector(v), fl.vector(v)[order], rtol=1e-5,
                        atol=1e-5, err_msg=v)
                for s in ("theta", "wca_energy", "energy", "virial"):
                    np.testing.assert_allclose(
                        fg.scalar(s)[0], fl.scalar(s)[0][order], rtol=1e-6,
                        atol=1e-8, err_msg=s)


# ---------------------------------------------------------------- drawing
class TestRenderEachFormat(VisualizeTestCase):

    def test_positions_from_each_file_type(self):
        """The command line makes a PNG from every file type."""
        for fmt in FILES:
            for which in (["--frame", "0"], ["--frame", "-1"],
                          ["--step", "100"]):
                with self.subTest(fmt=fmt, which=which):
                    out = self.out(f"{fmt}_{which[0][2:]}{which[1]}")
                    r = self.cli(self.path(fmt), *which, "--out", out)
                    self.assertEqual(r.returncode, 0, r.stderr)
                    px = self.assert_good_png(out, f"{fmt} {which}")
                    # disks are filled mid-grey (0.55 * 255 = 140)
                    self.assertGreater(np.sum(np.abs(px.astype(int) - 140) < 6),
                                       1000, "grey disks drawn")

    def test_same_frame_same_picture_from_every_file(self):
        """Positions only, same frame: the three files draw the same image."""
        imgs = {}
        for fmt in FILES:
            out = self.out(fmt)
            rf.render(self.traj[fmt].frame(1), out, title="", dpi=100)
            imgs[fmt] = self.assert_good_png(out, fmt).astype(float)
        for fmt in ("gsd", "lammps"):
            with self.subTest(fmt=fmt):
                self.assertEqual(imgs[fmt].shape, imgs["xyz"].shape)
                diff = np.abs(imgs[fmt] - imgs["xyz"])
                self.assertLess(diff.mean(), 0.5,
                                f"{fmt} image differs from xyz image")

    def test_color_bar_for_every_quantity(self):
        for fmt in RICH:
            fr = self.traj[fmt].frame(-1)
            plain = load_png(rf.render(fr, self.out(f"{fmt}_plain"),
                                       title="", dpi=100))
            for q in SCALARS + VECTORS + ("force_x", "velocity_y"):
                with self.subTest(fmt=fmt, color=q):
                    out = rf.render(fr, self.out(f"{fmt}_{q}"), color=q,
                                    title="", dpi=100)
                    px = self.assert_good_png(out, f"{fmt} --color {q}")
                    # the color bar makes the image wider than positions only
                    self.assertGreater(px.shape[1], plain.shape[1],
                                       "color bar added")

    def test_shading_varies_with_the_quantity(self):
        """Varying quantities give many disk shades; a constant gives one.

        At dpi 100 a disk interior is one flat grey of ~1900 pixels, while
        anti-aliased edges, text and the color bar use any one grey level for
        well under 1000 pixels. So the number of grey levels (excluding
        near-black and near-white) covering at least 1500 pixels is the
        number of distinct disk shades.
        """
        fr = self.traj["gsd"].frame(-1)

        def shades(color, **kw):
            px = load_png(rf.render(fr, self.out(f"lv_{color}"), color=color,
                                    title="", dpi=100, **kw))
            hist = np.bincount(px.ravel(), minlength=256)
            return int(np.sum(hist[40:216] >= 1500))

        self.assertLessEqual(shades("mass"), 1, "constant: one shade")
        self.assertLessEqual(shades("active_force"), 1, "|F_a| is constant")
        self.assertGreater(shades("theta"), 10, "random bearings: many")
        self.assertGreater(shades("wca_energy", log=True), 3)

    def test_log_scale_changes_the_image(self):
        fr = self.traj["lammps"].frame(-1)
        lin = load_png(rf.render(fr, self.out("lin"), color="force",
                                 title="", dpi=100))
        log = load_png(rf.render(fr, self.out("log"), color="force",
                                 log=True, title="", dpi=100))
        # tick labels differ, so the width may too; either way not the same
        self.assertTrue(lin.shape != log.shape or not np.array_equal(lin, log))

    def test_cmap_inverts(self):
        fr = self.traj["gsd"].frame(0)
        a = load_png(rf.render(fr, self.out("gray_r"), color="speed",
                               cmap="gray_r", title="", dpi=100))
        b = load_png(rf.render(fr, self.out("gray"), color="speed",
                               cmap="gray", title="", dpi=100))
        self.assertEqual(a.shape, b.shape)
        self.assertFalse(np.array_equal(a, b))

    def test_arrows_for_every_vector(self):
        """Arrows add black pixels compared with the same picture without.

        The baseline is the same frame with that vector set to zero: same
        (lighter) disks and layout, but no arrow is drawn.
        """
        for fmt in RICH:
            fr = self.traj[fmt].frame(-1)
            for v in VECTORS:
                zero = copy.deepcopy(fr)
                zero.vectors[v] = np.zeros_like(fr.vectors[v])
                base = load_png(rf.render(zero, self.out(f"{fmt}_{v}_none"),
                                          arrows=v, unit_arrows=True,
                                          title="", dpi=100))
                for unit in (False, True):
                    with self.subTest(fmt=fmt, arrows=v, unit=unit):
                        out = rf.render(fr, self.out(f"{fmt}_{v}_{unit}"),
                                        arrows=v, unit_arrows=unit, title="",
                                        dpi=100)
                        px = self.assert_good_png(out, f"{fmt} --arrows {v}")
                        crop = px[:base.shape[0], :base.shape[1]]
                        added = np.sum(crop < 40) - np.sum(base < 40)
                        # 64 arrows; even short ones are dozens of pixels
                        self.assertGreater(added, 64 * 20, "arrows drawn")

    def test_arrow_scale_changes_arrows(self):
        fr = self.traj["gsd"].frame(0)
        short = load_png(rf.render(fr, self.out("short"),
                                   arrows="active_force", arrow_scale=0.2,
                                   title="", dpi=100))
        long_ = load_png(rf.render(fr, self.out("long"),
                                   arrows="active_force", arrow_scale=0.6,
                                   title="", dpi=100))
        self.assertEqual(short.shape, long_.shape)
        # longer black arrows cover more pixels
        self.assertGreater(np.sum(long_ < 40), np.sum(short < 40))

    def test_shading_and_arrows_together(self):
        for fmt in RICH:
            with self.subTest(fmt=fmt):
                out = self.out(fmt)
                r = self.cli(self.path(fmt), "--step", "200", "--color",
                             "wca_energy", "--log", "--arrows", "force",
                             "--out", out)
                self.assertEqual(r.returncode, 0, r.stderr)
                self.assert_good_png(out, f"{fmt} shading + arrows")

    def test_frames_differ(self):
        for fmt in FILES:
            with self.subTest(fmt=fmt):
                a = load_png(rf.render(self.traj[fmt].frame(0),
                                       self.out(f"{fmt}_0"), title="",
                                       dpi=100))
                b = load_png(rf.render(self.traj[fmt].frame(2),
                                       self.out(f"{fmt}_2"), title="",
                                       dpi=100))
                self.assertEqual(a.shape, b.shape)
                self.assertFalse(np.array_equal(a, b))

    def test_all_frames_with_out_template(self):
        for fmt in FILES:
            with self.subTest(fmt=fmt):
                pattern = self.tmp / "movie" / fmt / "f_{frame:02d}_{step}.png"
                r = self.cli(self.path(fmt), "--all", "--dpi", "60", "--out",
                             pattern)
                self.assertEqual(r.returncode, 0, r.stderr)
                for k, step in enumerate(STEPS):
                    self.assert_good_png(
                        self.tmp / "movie" / fmt / f"f_{k:02d}_{step}.png",
                        f"{fmt} frame {k}")

    def test_default_output_folder(self):
        """Without --out, images go to png/ beside xyz/, gsd/, lammps/."""
        expected = {
            "xyz": "traj_xyz_step200.png",
            "gsd": "traj_gsd_step200_speed_arrows-velocity.png",
            "lammps": "traj_lammpstrj_step200_speed_arrows-velocity.png",
        }
        for fmt, name in expected.items():
            with self.subTest(fmt=fmt):
                extra = ([] if fmt == "xyz" else
                         ["--color", "speed", "--arrows", "velocity"])
                r = self.cli(self.path(fmt), "--dpi", "60", *extra)
                self.assertEqual(r.returncode, 0, r.stderr)
                self.assert_good_png(self.data / "png" / name, fmt)

    def test_list(self):
        for fmt in FILES:
            with self.subTest(fmt=fmt):
                r = self.cli(self.path(fmt), "--list")
                self.assertEqual(r.returncode, 0, r.stderr)
                self.assertIn("3 frames", r.stdout)
                self.assertIn("N = 64", r.stdout)
                if fmt == "xyz":
                    self.assertIn("positions only", r.stdout)
                else:
                    self.assertIn("active_force", r.stdout)


# ---------------------------------------------------------------- errors
class TestErrors(VisualizeTestCase):

    def assert_error(self, args, message):
        r = self.cli(*args)
        self.assertEqual(r.returncode, 1, f"{args} should fail")
        self.assertIn(message, r.stderr)

    def test_xyz_has_only_positions(self):
        for opt in ("--color", "--arrows"):
            with self.subTest(opt=opt):
                self.assert_error([self.path("xyz"), opt, "velocity"],
                                  "positions only")

    def test_unknown_quantity(self):
        for fmt in RICH:
            with self.subTest(fmt=fmt):
                self.assert_error([self.path(fmt), "--color", "nope"],
                                  "no quantity 'nope'")
                self.assert_error([self.path(fmt), "--arrows", "speed"],
                                  "no vector 'speed'")

    def test_bad_frame_or_step(self):
        for fmt in FILES:
            with self.subTest(fmt=fmt):
                self.assert_error([self.path(fmt), "--frame", "3"],
                                  "out of range")
                self.assert_error([self.path(fmt), "--step", "150"],
                                  "no frame at step 150")

    def test_several_frames_need_a_template(self):
        self.assert_error([self.path("gsd"), "--all", "--out",
                           self.tmp / "one.png"], "{step}")

    def test_unknown_file_type(self):
        bad = self.tmp / "traj.pdb"
        bad.write_text("not a trajectory\n")
        self.assert_error([bad], "unknown extension")

    def test_not_a_gsd_file(self):
        bad = self.tmp / "fake.gsd"
        bad.write_bytes(b"\0" * 300)
        self.assert_error([bad], "not a GSD file")


if __name__ == "__main__":
    unittest.main(verbosity=2)
