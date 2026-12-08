#!/bin/bash
#SBATCH --job-name=h2p_tdtest
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=16
#SBATCH --mem=30G
#SBATCH --time=01:00:00
#SBATCH --output=/scratch/user/u.hc302684/h2plus_runs/dev/tdtest_%j.out
module load intel/2023a
ulimit -s unlimited
export OMP_NUM_THREADS=16 OMP_PROC_BIND=spread OMP_PLACES=cores OMP_STACKSIZE=128M
D=/scratch/user/u.hc302684/h2plus_runs/dev
BIN=$D/h2plus_td
export H2P_NX=25 H2P_NY=25 H2P_NZ=41 H2P_HX=3.0 H2P_HY=3.0 H2P_HZ=5.0 H2P_SOFT=0.3
export FOURD_RMIN=1.6 FOURD_RMAX=6.0 FOURD_NR=23 FOURD_NST=3 FOURD_TOL=1e-7 FOURD_MAXIT=300 FOURD_RD=4.0
export EH_MKRYLOV=8 EH_NOUT=10 EH_CKPT=50 EH_DT=0.1 LASER_NCYC=2 LASER_OMEGA=0.2 LASER_T0=0
mk() { rm -rf $D/$1; mkdir -p $D/$1; cd $D/$1; }
merged() { cat fourd_td_*.dat | grep -v '^#' | sort -g -k1,1 -u; }
show() { merged | awk -v s=$1 'NR%s==1||1==0{printf "n=%5d t=%6.2f norm=%.8f lossE=%.6f lossR=%.6f <R>=%.5f sR=%.5f Pd=%.2e P0=%.8f P1=%.6f P2=%.6f\n",$1,$2,$3,$4,$5,$6,$7,$8,$10,$11,$12}'; }
echo "##### A: field-free TD of the 4D ground state (must stay stationary)"
mk td_free; LASER_E0=0.0 EH_NT=100 $BIN fourd-td > out.txt 2>&1; grep -E "BO:|4D omega|4D E_0|done in|stationary" out.txt | tail -5; show 4
echo "##### B: laser pulse (E0=0.05, w=0.2, 2 cycles)"
mk td_laser; cp ../td_free/fourd_states.bin .; LASER_E0=0.05 EH_NT=300 $BIN fourd-td > out.txt 2>&1; grep -E "stationary|STOP" out.txt | tail -2; show 4
echo "##### C: restart reproducibility (forced walltime stops)"
mk td_restart; cp ../td_free/fourd_states.bin .
LASER_E0=0.05 EH_NT=300 EH_WALL=0.001 $BIN fourd-td > o1.txt 2>&1; tail -1 o1.txt
LASER_E0=0.05 EH_NT=300 EH_WALL=8 $BIN fourd-td > o2.txt 2>&1; tail -1 o2.txt
LASER_E0=0.05 EH_NT=300 $BIN fourd-td > o3.txt 2>&1; tail -1 o3.txt
ls fourd_td_*.dat | tr '\n' ' '; echo
merged > $D/td_restart/m.txt; cd $D/td_laser; merged > m.txt; cmp m.txt $D/td_restart/m.txt && echo "RESTART vs UNINTERRUPTED: identical ($(wc -l < m.txt) rows)"
echo "##### D: convergence to t=30 (final-state observables)"
for cfg in "0.1 8 300 d1" "0.05 8 600 d2" "0.1 12 300 d3" "0.05 12 600 d4"; do set -- $cfg; mk td_conv_$4; cp ../td_free/fourd_states.bin .; LASER_E0=0.05 EH_DT=$1 EH_MKRYLOV=$2 EH_NT=$3 EH_NOUT=$3 EH_CKPT=$3 $BIN fourd-td > out.txt 2>&1; echo "dt=$1 m=$2: $(merged | tail -1 | awk '{printf "norm=%.10f <R>=%.8f sR=%.8f P0=%.8f P1=%.8f P2=%.8f",$3,$6,$7,$10,$11,$12}')"; done
