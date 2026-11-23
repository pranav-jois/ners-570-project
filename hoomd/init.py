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
    "rho_i":    [0.3],      # Initial density
    "rho_f":    [0.55],        # Final density to achieve MIPS
    "Pe":       [20],       # To be used to calculate fA
    "D_r":      [0.1],     # Rotational diffusion coefficient
    "dt":       [0.001],    # Integration timestep
    "kT":       [0.2],      # Simulation Temperature 
    "equiltime":    [10000],  # Time to equilibrate system
    "runtime":      [200000],  # Time to run simulation to achieve MIPS
}

if __name__ == "__main__":
    project = signac.init_project()
    for i, statepoint in enumerate(grid(gridspec)):
        statepoint["seed"] = i
        print("Opening job", statepoint)
        job = project.open_job(statepoint).init()
