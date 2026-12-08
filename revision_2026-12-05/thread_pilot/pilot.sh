#!/bin/bash
#SBATCH -A 155485224926
#SBATCH -J h2p_pilot
#SBATCH -N 1
#SBATCH -n 1
#SBATCH -c 16
#SBATCH --mem=16G
#SBATCH --time=14
#SBATCH --output=/scratch/user/u.hc302684/h2p_rev/pilot_%j.out
source /etc/profile
module load intel/2023a
ulimit -s unlimited
export OMP_PROC_BIND=spread OMP_PLACES=cores OMP_STACKSIZE=256M
cd /scratch/user/u.hc302684/h2p_rev || exit 1
echo "host $(hostname) $(date) nproc=$(env -u OMP_NUM_THREADS nproc) load=$(cut -d' ' -f1-3 /proc/loadavg)"
BIN=/scratch/user/u.hc302684/h2p_rev/h2plus_td
LAS="LASER_E0=0.05 LASER_OMEGA=0.057 LASER_NCYC=6 LASER_T0=100"
COM="MODE=x EH_MKRYLOV=8 EH_REQ=2.94444978440309 EH_DT=0.05 EH_CKPT=250 EH_NEN=200 EH_MASKW=2.0 H2P_SOFT=0.4 $LAS"
run() { # name threads n half nsteps dR v0
  mkdir pilot_$1 || return 1; cd pilot_$1 || return 1
  export OMP_NUM_THREADS=$2
  s=$(date +%s.%N)
  env $COM H2P_NX=$3 H2P_NY=$3 H2P_NZ=$3 H2P_HX=$4 H2P_HY=$4 H2P_HZ=$4 EH_NT=$5 EH_DELTAR=$6 EH_V0=$7 $BIN ehrenfest-laser > run.log 2>&1
  e=$(date +%s.%N); echo "$1 threads=$2 n=$3 box=$4 steps=$5 wall=$(echo "$e - $s" | bc) s"; grep "s/step\|R_eq\|start:" run.log | cut -c1-120; cd ..
}
run m4 4 81 10.0 1000 0.26127139 -6.15097325e-04
run m8 8 81 10.0 1000 0.26127139 -6.15097325e-04
run m16 16 81 10.0 1000 0.26127139 -6.15097325e-04
run b14t8 8 113 14.0 300 0.0 0.0
echo "end $(date)"
