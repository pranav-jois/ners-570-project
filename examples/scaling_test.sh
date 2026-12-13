#!/bin/bash
#SBATCH --job-name=md_scaling
#SBATCH --account=ners570f26_class
#SBATCH --partition=standard
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=36
#SBATCH --mem=8g
#SBATCH --time=02:00:00
#SBATCH --output=scaling_test_%j.log

# run from examples/:   sbatch scaling_test.sh

module purge
module load gcc cmake

cmake -S .. -B ../build -DCMAKE_BUILD_TYPE=Release
cmake --build ../build --target md_sim -j

EXE=../../build/MD_sims/app/md_sim
nthreads="1 2 4 8 12 16 18 24 32 36"
nper=2500    # particles per thread for weak scaling

export OMP_PROC_BIND=close
export OMP_PLACES=cores

mkdir -p scaling_runs_v2
cp scaling_params.txt scaling_runs_v2/
cd scaling_runs_v2

echo "Strong scaling test starting"
echo "------------------------Strong scaling" > strong_results.txt
for r in 1 2 3
do
    echo "************ Run=${r}" >> strong_results.txt
    for nt in $nthreads
    do
        echo " nthreads= ${nt}" >> strong_results.txt
        OMP_NUM_THREADS=${nt} ${EXE} scaling_params.txt >> strong_results.txt
    done
done

echo "Weak scaling test starting"
echo "------------------------Weak scaling" > weak_results.txt
for r in 1 2 3
do
    echo "************ Run=${r}" >> weak_results.txt
    for nt in $nthreads
    do
        sed "s/^N .*/N   = $((nper*nt))/" scaling_params.txt > weak_params.txt
        echo " nthreads= ${nt} N= $((nper*nt))" >> weak_results.txt
        OMP_NUM_THREADS=${nt} ${EXE} weak_params.txt >> weak_results.txt
    done
done

# strong: speedup = T1/Tp, eff = T1/(p*Tp), relative to each run's 1-thread time
awk '
/^\*+ Run=/ {
    print
    printf "%-8s %10s %8s %8s\n", "threads", "time(s)", "speedup", "eff(%)"
}

/nthreads=/ {
    label = $2
}

/^Done:/ {
    time = $5
    if (label == "1") base_time = time
    printf "%-8s %10.3f %8.2f %8.1f\n", label, time, base_time / time, \
           100 * base_time / time / label
}
' strong_results.txt | tee ../strong_speedup.txt

# weak: N grows with threads, eff = T1/Tp
awk '
/^\*+ Run=/ {
    print
    printf "%-8s %8s %10s %8s\n", "threads", "N", "time(s)", "eff(%)"
}

/nthreads=/ {
    label = $2
    n = $4
}

/^Done:/ {
    time = $5
    if (label == "1") base_time = time
    printf "%-8s %8s %10.3f %8.1f\n", label, n, time, 100 * base_time / time
}
' weak_results.txt | tee ../weak_speedup.txt
