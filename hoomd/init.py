import itertools
import argparse
import signac
import numpy as np

def grid(gridspec):
    '''
    Input: dictionary whose keys correspond to parameter names.
    Keys are associated with iterable values that each parameter could be.
    Outputs: sequence of dictionaries where each has unique combo of parameter values.
    '''
    for values in itertools.product(*gridspec.values()):
        yield dict(zip(gridspec.keys(), values))


gridspec = {
    "N_dup":    range(1),   # Number of duplicates
    "N":        [50000],     # Number of particles
    "rho_i":    [0.3],      # Initial density
    "rho_f":    [0.55],     # Final density to achieve MIPS
    "Pe":       [20],       # To be used to calculate fA
    "D_r":      [0.1],      # Rotational diffusion coefficient
    "dt":       [0.001],    # Integration timestep
    "kT":       [0.2],      # Not used: OverdampedViscous adds no thermal noise
    "equiltime":    [10000],   # Steps at rho_i before compressing
    "compresstime": [20000],   # Steps to compress from rho_i to rho_f
                               # (so rho_f is reached at step 30000)
    "runtime":      [100000],  # Last step (same as md_sim's num_timesteps)
    "output_freq":  [500],    # GSD frame every this many steps (as md_sim):
                               # 201 frames, step 0 included
}

if __name__ == "__main__":
    project = signac.init_project()
    for i, statepoint in enumerate(grid(gridspec)):
        statepoint["seed"] = i
        print("Opening job", statepoint)
        job = project.open_job(statepoint).init()
