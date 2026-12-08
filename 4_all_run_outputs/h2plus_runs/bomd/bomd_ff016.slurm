#!/bin/bash
# a=0.16 field-free BOMD rerun: on the h=0.1 grid the CG residual floors at 1e-11 to 4e-11, so tol 2e-12 hit the cap every step
#SBATCH --job-name=h2p_bomd16
#SBATCH --account=155485224926
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=12
#SBATCH --mem=24G
#SBATCH --time=10:00:00
#SBATCH --output=%x_%j.out
module load intel/2023a
ulimit -s unlimited
export OMP_NUM_THREADS=12 OMP_STACKSIZE=256M
cd ff016 && rm -f bomd_traj.dat run.log
env H2P_NX=101 H2P_NY=101 H2P_NZ=121 H2P_HX=5.0 H2P_HY=5.0 H2P_HZ=6.0 H2P_SOFT=0.16 EH_REQ=2.30307836205565 BOMD_DT=0.5 BOMD_NT=6001 BOMD_TOL=5e-11 BOMD_MAXIT=400 /scratch/user/u.hc302684/h2plus_runs/dev/h2plus_td bomd > run.log 2>&1
grep -A6 "^BOMD done" run.log
