#!/bin/bash
#SBATCH -A 155485224926
#SBATCH -J h2p_r0
#SBATCH -N 1
#SBATCH -n 1
#SBATCH -c 8
#SBATCH --mem=16G
#SBATCH --time=52
#SBATCH --output=/scratch/user/u.hc302684/h2p_rev/r0_%j.out
source /etc/profile
module load intel/2023a
ulimit -s unlimited
export OMP_STACKSIZE=256M
cd /scratch/user/u.hc302684/h2p_rev || exit 1
echo "host $(hostname) $(date) nproc=$(env -u OMP_NUM_THREADS nproc) load=$(cut -d' ' -f1-3 /proc/loadavg)"
BIN=/scratch/user/u.hc302684/h2p_rev/h2plus_td
LAS="LASER_E0=0.05 LASER_OMEGA=0.057 LASER_NCYC=6 LASER_T0=100"
G40="H2P_NX=81 H2P_NY=81 H2P_NZ=81 H2P_HX=10.0 H2P_HY=10.0 H2P_HZ=10.0 H2P_SOFT=0.4 EH_REQ=2.94444978440309"
G32="H2P_NX=101 H2P_NY=101 H2P_NZ=101 H2P_HX=10.0 H2P_HY=10.0 H2P_HZ=10.0 H2P_SOFT=0.32 EH_REQ=2.72929317423372"
BO="BOMD_DT=0.5 BOMD_TOL=2e-12 BOMD_MAXIT=400"
mkdir r0_ec040 r0_bo040 r0_bo032 || exit 1
export OMP_NUM_THREADS=4
# lane A: Ehrenfest a=0.40 from <R>_0 = 3.0200488 at rest, to t = 775 (15500 steps), clean stop at 2900 s
( cd r0_ec040 && s=$(date +%s); env $G40 $LAS MODE=x EH_MKRYLOV=8 EH_DELTAR=0.07559901559691 EH_V0=0.0 EH_DT=0.05 EH_NT=15500 EH_CKPT=1000 EH_NEN=200 EH_MASKW=2.0 EH_WALL=2900 $BIN ehrenfest-laser > run.log 2>&1; echo "ec040 wall $(( $(date +%s) - s )) s" ) &
# lane B: BOMD a=0.40 full (t=1500), then BOMD a=0.32 to t = 800 (1601 steps)
( cd r0_bo040 && s=$(date +%s); env $G40 $LAS $BO EH_DELTAR=0.07559901559691 EH_V0=0.0 BOMD_NT=3001 $BIN bomd-laser > run.log 2>&1; echo "bo040 wall $(( $(date +%s) - s )) s"
  cd ../r0_bo032 && s=$(date +%s); env $G32 $LAS $BO EH_DELTAR=0.07346224576628 EH_V0=0.0 BOMD_NT=1601 $BIN bomd-laser > run.log 2>&1; echo "bo032 wall $(( $(date +%s) - s )) s" ) &
wait
echo "end $(date)"
