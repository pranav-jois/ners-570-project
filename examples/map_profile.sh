#!/bin/bash
#SBATCH --job-name=md_map
#SBATCH --account=ners570f26_class
#SBATCH --partition=standard
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=36
#SBATCH --mem=8g
#SBATCH --time=00:30:00
#SBATCH --output=map_profile_%j.log

# MAP profile of the fastest strong scaling run (36 threads, N = 40000)
# run from examples/:   sbatch map_profile.sh

module purge
module load gcc cmake linaro-forge/24.0.4

# same optimization plus -g, so MAP can attribute time to source lines;
# separate build folder so the Release build used for timing is untouched
cmake -S .. -B ../build_prof -DCMAKE_BUILD_TYPE=RelWithDebInfo
cmake --build ../build_prof --target md_sim -j

EXE=$(pwd)/../build_prof/MD_sims/app/md_sim    # absolute, set before cd
nt=36

export OMP_NUM_THREADS=${nt}
export OMP_PROC_BIND=close
export OMP_PLACES=cores

mkdir -p map_p4
cp scaling_params.txt map_p4/
cd map_p4

map --profile --no-mpi -o md_sim_${nt}threads.map ${EXE} scaling_params.txt
