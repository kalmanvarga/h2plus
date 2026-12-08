#!/bin/bash
# Cluster runs still needed for the H2+ paper (prepared 2026-11-02). Run on ACES from any directory:
#   bash /scratch/user/u.hc302684/h2plus_runs/fill_tools/aces_remaining_runs.sh
# needs fill_tools/make_ens.py next to this script, and the production binary and chain script in dev/.
# Run directories follow the existing cluster names (M2 = a 0.40, M3 = a 0.32); data/ in the paper uses a-based names.
set -e
cd /scratch/user/u.hc302684/h2plus_runs
B=/scratch/user/u.hc302684/h2plus_runs/dev/run_h2plus_chain.sh
BIN=/scratch/user/u.hc302684/h2plus_runs/dev/h2plus_td
T=/scratch/user/u.hc302684/h2plus_runs/fill_tools
chain() {  # dir name njobs extra-sbatch-opts exports
  local dir=$1 name=$2 n=$3 opts=$4 exp=$5 prev="" id
  mkdir -p $dir
  for i in $(seq $n); do
    id=$(sbatch --parsable ${prev:+--dependency=afterany:$prev} $opts --chdir=$PWD/$dir -J $name --export=ALL,$exp $B)
    prev=$id; echo "$name $i job $id"
  done
}
LAS="LASER_E0=0.05,LASER_OMEGA=0.057,LASER_NCYC=6,LASER_T0=100"
G40="H2P_NX=81,H2P_NY=81,H2P_NZ=81,H2P_HX=10.0,H2P_HY=10.0,H2P_HZ=10.0,H2P_SOFT=0.4"
G32="H2P_NX=101,H2P_NY=101,H2P_NZ=101,H2P_HX=10.0,H2P_HY=10.0,H2P_HZ=10.0,H2P_SOFT=0.32"
FD="EH_MKRYLOV=8,FOURD_RMIN=1.6,FOURD_RMAX=10.0,FOURD_NR=57,FOURD_NST=4,FOURD_TOL=1e-5,FOURD_MAXIT=300,FOURD_RD=6.0,FOURD_RMASKW=1.5,EH_DT=0.05,EH_NT=30000,EH_CKPT=1000,EH_NOUT=100,EH_MASKW=2.0"

# 1. Table IV: 4D laser runs at theta = 30 and 60 degrees, a = 0.40 (same settings as orient_M2/fourd_th45; ~20 h each)
for th in 30 60; do
  chain orient_M2/fourd_th$th h2p_o4d$th 2 "" "MODE=fourd-td,BIN=$BIN,$G40,$FD,$LAS,LASER_THETA=$th"
done

# 2. Table III: 32-member Wigner ensemble for a = 0.32 (recipe of ens_M2; 4D ground state <R> 2.80275542, sigma_R 0.27977130;
#    R_eq of this grid 2.72929317, the start of the single Ehrenfest run ehrenfest_laser_M3; ~0.5 h each)
mkdir -p ens_M3
python3 $T/make_ens.py 2.80275542 0.27977130 2.72929317 32 2026 ens_M3/ens_params.txt
while read i dR v R0; do
  chain ens_M3/m$i h2p_e3_$i 1 "" "MODE=ehrenfest-laser,BIN=$BIN,$G32,EH_MKRYLOV=8,EH_REQ=2.72929317,EH_DELTAR=$dR,EH_V0=$v,EH_DT=0.05,EH_NT=30000,EH_CKPT=2000,EH_NEN=200,$LAS,EH_MASKW=2.0"
done < ens_M3/ens_params.txt

# 3. Optional: 4D stationary states for the near-Coulomb model a = 0.08 (h = 0.05; box and R grid as fourd_M1).
#    ~6e8 grid points, ~150 GB. Uncomment to submit.
# chain fourd_a008 h2p_4d008 1 "--cpus-per-task=48 --mem=360G" "MODE=fourd,BIN=$BIN,H2P_NX=201,H2P_NY=201,H2P_NZ=241,H2P_HX=5.0,H2P_HY=5.0,H2P_HZ=6.0,H2P_SOFT=0.080346679687500006,FOURD_RMIN=1.2,FOURD_RMAX=3.6,FOURD_NR=61,FOURD_NST=4,FOURD_TOL=1e-5,FOURD_MAXIT=600"
