#!/bin/bash
#SBATCH --job-name=mips_tpcf
#SBATCH --account=ners570f26_class
#SBATCH --partition=standard
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=36
#SBATCH --mem=8g
#SBATCH --time=01:00:00
#SBATCH --output=tpcf_run_%j.log

# One long MIPS run on 36 threads, then xi(r) of every frame (md_tpcf).
# run from examples/:   sbatch tpcf_run.sh

module purge
module load gcc cmake

cmake -S .. -B ../build -DCMAKE_BUILD_TYPE=Release
cmake --build ../build --target md_sim md_tpcf -j

EXE=../../../build/MD_sims/app/md_sim
TPCF=../../../build/MD_sims/app/md_tpcf

export OMP_NUM_THREADS=36
export OMP_PROC_BIND=close
export OMP_PLACES=cores

mkdir -p runs/mips_long
cp mips_long.txt runs/mips_long/params.txt
cd runs/mips_long

echo "Simulation starting"
${EXE} params.txt > mips_long.out

echo "TPCF starting"
${TPCF} .
