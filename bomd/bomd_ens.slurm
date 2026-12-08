#!/bin/bash
# BOMD ensembles on the initial conditions of the Ehrenfest ensembles (ens_params.txt: idx R0-Req v0 R0),
# pulse along the bond, same grids and settings as las040 / las032 in bomd_runs.slurm. 64 runs, 6 at a time, 4 threads each.
#SBATCH --job-name=h2p_bomdens
#SBATCH --account=155485224926
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=24
#SBATCH --mem=48G
#SBATCH --time=12:00:00
#SBATCH --output=%x_%j.out
module load intel/2023a
ulimit -s unlimited
export OMP_NUM_THREADS=4 OMP_STACKSIZE=256M
export BIN=/scratch/user/u.hc302684/h2plus_runs/dev/h2plus_td
export LAS="LASER_E0=0.05 LASER_OMEGA=0.057 LASER_NCYC=6 LASER_T0=100 BOMD_DT=0.5 BOMD_NT=3001 BOMD_TOL=2e-12 BOMD_MAXIT=400"
export G040="H2P_NX=81 H2P_NY=81 H2P_NZ=81 H2P_HX=10.0 H2P_HY=10.0 H2P_HZ=10.0 H2P_SOFT=0.4 EH_REQ=2.94444978440309"
export G032="H2P_NX=101 H2P_NY=101 H2P_NZ=101 H2P_HX=10.0 H2P_HY=10.0 H2P_HZ=10.0 H2P_SOFT=0.32 EH_REQ=2.72929317423372"
run() {  # ens idx dR v0
  local g; [ $1 = ens040 ] && g=$G040 || g=$G032
  mkdir -p $1/m$2 && cd $1/m$2 && [ ! -f done ] && env $g $LAS EH_DELTAR=$3 EH_V0=$4 $BIN bomd-laser > run.log 2>&1 && touch done
}
export -f run
{ awk "{print \"ens032\",\$1,\$2,\$3}" ens032/ens_params.txt; awk "{print \"ens040\",\$1,\$2,\$3}" ens040/ens_params.txt; } | xargs -P 6 -L 1 bash -c "run \$0 \$1 \$2 \$3"
for e in ens040 ens032; do echo "== $e"; for d in $e/m*; do echo "$d $(grep -h "^BOMD done\|unconverged\|stopped" $d/run.log | tr "\n" " ")"; done; done
