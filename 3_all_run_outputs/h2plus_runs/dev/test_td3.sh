#!/bin/bash
#SBATCH --job-name=h2p_tdtest3
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=16
#SBATCH --mem=30G
#SBATCH --time=00:40:00
#SBATCH --output=/scratch/user/u.hc302684/h2plus_runs/dev/tdtest3_%j.out
module load intel/2023a
ulimit -s unlimited
export OMP_NUM_THREADS=16 OMP_PROC_BIND=spread OMP_PLACES=cores OMP_STACKSIZE=128M
D=/scratch/user/u.hc302684/h2plus_runs/dev
BIN=$D/h2plus_td
export H2P_NX=33 H2P_NY=33 H2P_NZ=49 H2P_HX=4.0 H2P_HY=4.0 H2P_HZ=6.0 H2P_SOFT=0.3
export FOURD_RMIN=1.6 FOURD_RMAX=6.0 FOURD_NR=23 FOURD_NST=3 FOURD_TOL=1e-7 FOURD_MAXIT=300 FOURD_RD=4.0
export LASER_E0=0.08 LASER_OMEGA=0.15 LASER_NCYC=3 LASER_T0=0 EH_MASKW=1.0 FOURD_RMASKW=1.0 EH_MKRYLOV=8
mk() { rm -rf $D/$1; mkdir -p $D/$1; cd $D/$1; }
merged() { cat fourd_td_*.dat | grep -v '^#' | sort -g -k1,1 -u; }
mk m_dt1; cp ../td_free/fourd_states.bin .
for cfg in "0.1 600 a" "0.05 1200 b" "0.025 2400 c"; do set -- $cfg; mk m_dt_$3; cp ../td_free/fourd_states.bin .; EH_DT=$1 EH_NT=$2 EH_NOUT=$2 EH_CKPT=$2 $BIN fourd-td > out.txt 2>&1; echo "dt=$1 to t=60: $(merged | tail -1 | awk '{printf "norm=%.6f lossE=%.6f <R>=%.6f sR=%.6f P0=%.6f P1=%.5f P2=%.6f",$3,$4,$6,$7,$10,$11,$12}')"; done
