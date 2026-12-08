#!/bin/bash
# Re-run the three laser jobs with box +-10 (absorber no longer overlaps the bound state). Clears the invalid old outputs first.
cd /scratch/user/u.hc302684/h2plus_runs
B=dev/run_h2plus_chain.sh
BIN=/scratch/user/u.hc302684/h2plus_runs/dev/h2plus_td
for d in ehrenfest_laser_M1 ehrenfest_laser_M2 fourd_td_M2; do find $d -mindepth 1 -delete; done
chain() {  # dir name nchain exports...
  local dir=$1 name=$2 n=$3 exp=$4 prev="" id
  for i in $(seq $n); do
    id=$(sbatch --parsable ${prev:+--dependency=afterany:$prev} --chdir=$PWD/$dir -J $name --export=ALL,$exp $B) || exit 1
    prev=$id; echo "$name $i job $id"
  done
}
chain ehrenfest_laser_M1 h2p_laser 2 "MODE=ehrenfest-laser,BIN=$BIN,H2P_NX=201,H2P_NY=201,H2P_NZ=201,H2P_HX=10.0,H2P_HY=10.0,H2P_HZ=10.0,H2P_SOFT=0.16,EH_RLO=1.7,EH_RHI=2.6,EH_NSCAN=19,EH_MKRYLOV=8,EH_DT=0.05,EH_NT=36000,EH_CKPT=2000,EH_NEN=200,EH_DELTAR=0.0,LASER_E0=0.06,LASER_OMEGA=0.057,LASER_NCYC=10,LASER_T0=100,EH_MASKW=1.5"
chain ehrenfest_laser_M2 h2p_lasM2 2 "MODE=ehrenfest-laser,BIN=$BIN,H2P_NX=81,H2P_NY=81,H2P_NZ=81,H2P_HX=10.0,H2P_HY=10.0,H2P_HZ=10.0,H2P_SOFT=0.4,EH_MKRYLOV=8,EH_RLO=1.8,EH_RHI=4.2,EH_NSCAN=25,EH_DT=0.05,EH_NT=30000,EH_CKPT=2000,EH_NEN=200,EH_DELTAR=0.0,LASER_E0=0.05,LASER_OMEGA=0.057,LASER_NCYC=6,LASER_T0=100,EH_MASKW=2.0"
chain fourd_td_M2 h2p_4dtd 3 "MODE=fourd-td,BIN=$BIN,H2P_NX=81,H2P_NY=81,H2P_NZ=81,H2P_HX=10.0,H2P_HY=10.0,H2P_HZ=10.0,H2P_SOFT=0.4,EH_MKRYLOV=8,FOURD_RMIN=1.6,FOURD_RMAX=10.0,FOURD_NR=57,FOURD_NST=4,FOURD_TOL=1e-5,FOURD_MAXIT=300,FOURD_RD=6.0,FOURD_RMASKW=1.5,EH_MASKW=2.0,EH_DT=0.05,EH_NT=30000,EH_CKPT=1000,EH_NOUT=100,LASER_E0=0.05,LASER_OMEGA=0.057,LASER_NCYC=6,LASER_T0=100,EHR_DIR=/scratch/user/u.hc302684/h2plus_runs/ehrenfest_laser_M2"
