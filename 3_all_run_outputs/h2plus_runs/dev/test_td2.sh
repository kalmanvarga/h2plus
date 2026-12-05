#!/bin/bash
#SBATCH --job-name=h2p_tdtest2
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=16
#SBATCH --mem=30G
#SBATCH --time=01:00:00
#SBATCH --output=/scratch/user/u.hc302684/h2plus_runs/dev/tdtest2_%j.out
module load intel/2023a
ulimit -s unlimited
export OMP_NUM_THREADS=16 OMP_PROC_BIND=spread OMP_PLACES=cores OMP_STACKSIZE=128M
D=/scratch/user/u.hc302684/h2plus_runs/dev
BIN=$D/h2plus_td
export H2P_NX=33 H2P_NY=33 H2P_NZ=49 H2P_HX=4.0 H2P_HY=4.0 H2P_HZ=6.0 H2P_SOFT=0.3     # h=0.25
export FOURD_RMIN=1.6 FOURD_RMAX=6.0 FOURD_NR=23 FOURD_NST=3 FOURD_TOL=1e-7 FOURD_MAXIT=300 FOURD_RD=4.0
export EH_NOUT=20 LASER_NCYC=2 LASER_OMEGA=0.2 LASER_T0=0
mk() { rm -rf $D/$1; mkdir -p $D/$1; cd $D/$1; }
merged() { cat fourd_td_*.dat | grep -v '^#' | sort -g -k1,1 -u; }
show() { merged | awk -v s=$1 'NR%s==1{printf "n=%5d t=%6.2f norm=%.10f lossE=%.3e lossR=%.3e <R>=%.6f sR=%.6f P0=%.10f P1=%.3e\n",$1,$2,$3,$4,$5,$6,$7,$10,$11}'; }
echo "##### A2: field-free, NO masks (must stay stationary: norm=1, P0=1, <R> const) dt=0.05 m=8"
mk td_free; LASER_E0=0.0 EH_MASKW=0 FOURD_RMASKW=0 EH_DT=0.05 EH_MKRYLOV=8 EH_NT=400 EH_CKPT=400 $BIN fourd-td > out.txt 2>&1; grep -E "4D omega|4D E_0" out.txt; show 6
echo "##### D2: weak laser, NO masks; norm drift = propagation error. to t=20"
for cfg in "0.1 8 200 a" "0.05 8 400 b" "0.05 12 400 c" "0.025 8 800 d" "0.025 12 800 e"; do set -- $cfg; mk td_c_$4; cp ../td_free/fourd_states.bin .; LASER_E0=0.02 EH_MASKW=0 FOURD_RMASKW=0 EH_DT=$1 EH_MKRYLOV=$2 EH_NT=$3 EH_NOUT=$3 EH_CKPT=$3 $BIN fourd-td > out.txt 2>&1; echo "dt=$1 m=$2: $(merged | tail -1 | awk '{printf "norm=%.12f <R>=%.9f sR=%.9f P0=%.10f P1=%.8f P2=%.8f <z>=%.9f",$3,$6,$7,$10,$11,$12,$9}')  [$(grep -o '[0-9.]* s/step' out.txt | tail -1)]"; done
echo "##### B2: strong pulse WITH masks, box big enough (ionization + stats)"
mk td_laser; cp ../td_free/fourd_states.bin .; LASER_E0=0.08 LASER_OMEGA=0.15 LASER_NCYC=3 EH_MASKW=1.0 FOURD_RMASKW=1.0 EH_DT=0.05 EH_MKRYLOV=8 EH_NT=1200 EH_CKPT=400 $BIN fourd-td > out.txt 2>&1; show 6
python3 - <<PY 2>/dev/null
PY
