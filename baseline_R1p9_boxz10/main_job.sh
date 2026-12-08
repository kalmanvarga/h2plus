#!/bin/bash
#SBATCH --job-name=h2plus_boxz10
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=64
#SBATCH --mem=20G
#SBATCH --time=48:00:00
#SBATCH --output=h2plus_%j.out
#SBATCH --error=h2plus_%j.err

module purge
module load intel/2023a

ulimit -s unlimited

export OMP_NUM_THREADS=${SLURM_CPUS_PER_TASK}
export OMP_PROC_BIND=spread
export OMP_PLACES=cores
export OMP_DYNAMIC=false
export OMP_STACKSIZE=128M

PROJECT="H2_ion_vrlt"
echo "$(date '+%F %T'),${SLURM_JOB_ID},${PROJECT}" >> "$HOME/.project_usage.log"

cd $SLURM_SUBMIT_DIR
ifx -O3 -qopenmp h2plus_full_update.f90 -qmkl -o h2plus

# baseline = BO curve + polynomial minimum fit + vibrational levels + HF/FD force check at R=1.9 bohr
export H2P_NZ=401 H2P_HZ=10.0   # elongated box along the bond, same 0.05 bohr spacing
./h2plus baseline
