#!/bin/bash
# a=0.16 field-free Ehrenfest, t = 0-500, follow-up to ehr016_check: excitation barely changed with dt 0.025 but fell 44% with
# Krylov 12, so test Krylov convergence at dt 0.05: kry16, kry24.
#SBATCH --job-name=h2p_ehr016kry
#SBATCH --account=155485224926
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=24
#SBATCH --mem=24G
#SBATCH --time=04:00:00
#SBATCH --output=%x_%j.out
module load intel/2023a
ulimit -s unlimited
export OMP_NUM_THREADS=12 OMP_STACKSIZE=256M
BIN=/scratch/user/u.hc302684/h2plus_runs/dev/h2plus_td
G="H2P_NX=101 H2P_NY=101 H2P_NZ=121 H2P_HX=5.0 H2P_HY=5.0 H2P_HZ=6.0 H2P_SOFT=0.16 EH_REQ=2.30307836205565 EH_CKPT=1000000 EH_DT=0.05 EH_NT=10000 EH_NEN=20"
mkdir -p kry16 kry24
(cd kry16 && env $G EH_MKRYLOV=16 $BIN ehrenfest > run.log 2>&1) &
(cd kry24 && env $G EH_MKRYLOV=24 $BIN ehrenfest > run.log 2>&1) &
wait
