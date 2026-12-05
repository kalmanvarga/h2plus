#!/bin/bash
# a=0.16 field-free Ehrenfest (grid of ehrenfest_M1), t = 0-500: is the slow electronic excitation seen in
# ehrenfest_M1 (2e-6 hartree by t=3000, absent for a=0.32/0.40) a propagator artifact?  dt025: half step; kry12: Krylov 12.
#SBATCH --job-name=h2p_ehr016chk
#SBATCH --account=155485224926
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=24
#SBATCH --mem=24G
#SBATCH --time=05:00:00
#SBATCH --output=%x_%j.out
module load intel/2023a
ulimit -s unlimited
export OMP_NUM_THREADS=12 OMP_STACKSIZE=256M
BIN=/scratch/user/u.hc302684/h2plus_runs/dev/h2plus_td
G="H2P_NX=101 H2P_NY=101 H2P_NZ=121 H2P_HX=5.0 H2P_HY=5.0 H2P_HZ=6.0 H2P_SOFT=0.16 EH_REQ=2.30307836205565 EH_CKPT=1000000"
mkdir -p dt025 kry12
(cd dt025 && env $G EH_DT=0.025 EH_NT=20000 EH_NEN=40 $BIN ehrenfest > run.log 2>&1) &
(cd kry12 && env $G EH_DT=0.05 EH_NT=10000 EH_MKRYLOV=12 EH_NEN=20 $BIN ehrenfest > run.log 2>&1) &
wait
