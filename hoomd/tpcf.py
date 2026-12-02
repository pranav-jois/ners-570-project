import gsd.hoomd
import matplotlib.pyplot as plt
import numpy as np

plt.style.use("ggplot")

DATA = "/home/kabelo/ners-570-project/hoomd/workspace/27eabc69a4f906af9e3038fb3d077634/"
# lattice = gsd.hoomd.open(DATA+"lattice.gsd", mode="r")
# mips = gsd.hoomd.open(DATA+"MIPS.gsd", mode="r")

def generate_randoms(lbox, nrandoms):
    rng = np.random.default_rng(seed=42)
    return rng.uniform(low=0, high=lbox, size=(nrandoms, nrandoms))


with gsd.hoomd.open(DATA+"final_frame.gsd", mode="r") as traj:
    frame = traj[0]
    N = frame.particles.N
    pos = frame.particles.position[:,:2]
    # print(pos)
    box = frame.configuration.box[:2]
    # print(box)
    lbox = box[0]

rbins = np.logspace(np.log10(0.1), np.log10(5), 16)
rbin_centers = 0.5 * (rbins[1:] + rbins[:-1])
randoms = generate_randoms(lbox, 50000)
print("\nGenerated 50000 randoms.")

