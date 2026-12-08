#!/bin/bash
# Resubmit the a = 0.32 Wigner ensemble (section 2 of aces_remaining_runs.sh) with the recipe of ens_M2:
# moment matching to the population (ddof = 0) standard deviation. The first submission (jobs 2281513-2281544)
# scaled with the sample sd (ddof = 1), which leaves the ensemble widths 1.6% below the 4D sigma_R.
# Refuses to run while any h2p_e3_* job is still in the queue. Usage, after cancelling the old jobs:
#   bash /scratch/user/u.hc302684/h2plus_runs/fill_tools/aces_resubmit_ens_M3.sh
set -e
cd /scratch/user/u.hc302684/h2plus_runs
n=$(squeue -h -u $USER -o %j | grep -c '^h2p_e3_' || true)
if [ "$n" -ne 0 ]; then echo "$n h2p_e3_* jobs still queued; cancel them first: scancel {2281513..2281544}"; exit 1; fi
if [ -e ens_M3_ddof1 ]; then echo "ens_M3_ddof1 already exists; resubmission was already done?"; exit 1; fi
B=/scratch/user/u.hc302684/h2plus_runs/dev/run_h2plus_chain.sh
BIN=/scratch/user/u.hc302684/h2plus_runs/dev/h2plus_td
T=/scratch/user/u.hc302684/h2plus_runs/fill_tools
LAS="LASER_E0=0.05,LASER_OMEGA=0.057,LASER_NCYC=6,LASER_T0=100"
G32="H2P_NX=101,H2P_NY=101,H2P_NZ=101,H2P_HX=10.0,H2P_HY=10.0,H2P_HZ=10.0,H2P_SOFT=0.32"
grep -q 'std()' $T/make_ens.py || { echo "fill_tools/make_ens.py is still the ddof = 1 version"; exit 1; }
mv ens_M3 ens_M3_ddof1
mkdir ens_M3
python3 $T/make_ens.py 2.80275542 0.27977130 2.72929317 32 2026 ens_M3/ens_params.txt
while read i dR v R0; do
  mkdir -p ens_M3/m$i
  id=$(sbatch --parsable --chdir=$PWD/ens_M3/m$i -J h2p_e3_$i --export=ALL,MODE=ehrenfest-laser,BIN=$BIN,$G32,EH_MKRYLOV=8,EH_REQ=2.72929317,EH_DELTAR=$dR,EH_V0=$v,EH_DT=0.05,EH_NT=30000,EH_CKPT=2000,EH_NEN=200,$LAS,EH_MASKW=2.0 $B)
  echo "h2p_e3_$i job $id"
done < ens_M3/ens_params.txt
