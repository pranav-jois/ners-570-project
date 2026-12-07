# Runs
./submit.sh params.txt            # run locally
./check_run.sh runs/<name>        # check a finished run

# Vizualization
./visualize.sh runs/<name> [step] 			# black-and-white PNGs into runs/<name>/png/
python3 visualize_example.py runs/<name>   	# the same from Python

## Visualization options: 
tools/render_frame.py run/xyz/traj.xyz                          # positions, last frame
tools/render_frame.py run/gsd/traj.gsd --step 5000 --color speed --arrows active_force
tools/render_frame.py run/lammps/traj.lammpstrj --color wca_energy --log --arrows force
tools/render_frame.py run/gsd/traj.gsd --all --arrows orientation --unit-arrows --out movie/f_{frame:04d}.png
tools/render_frame.py run/gsd/traj.gsd --list                   # what this file can plot

### creds to Claude for expanding visualization code options.
