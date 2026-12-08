#!/bin/bash
# Born-Oppenheimer MD for the H2+ paper (mode bomd / bomd-laser of h2plus_full_update.f90).
# Each run uses the grid and starting point of the Ehrenfest run it is compared with:
#   ff016 ff032 ff040   field-free, R_eq+0.02 at rest (Table II; grids of ehrenfest_M1, the a=0.32 workstation run, ehrenfest_M2)
#   las040 las032       pulse along the bond, from R_eq at rest (Table III, Figs. 3 and 5; grids of ehrenfest_laser_M2/M3)
#   las040_dt025        time-step check of las040
# Six runs side by side, 4 threads each.
#SBATCH --job-name=h2p_bomd
#SBATCH --account=155485224926
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=24
#SBATCH --mem=48G
#SBATCH --time=12:00:00
#SBATCH --output=%x_%j.out
module load intel/2023a
ulimit -s unlimited
export OMP_NUM_THREADS=4 OMP_STACKSIZE=256M
BIN=/scratch/user/u.hc302684/h2plus_runs/dev/h2plus_td
TOL=${TOL:-2e-12}   # squared CG residual; the floor on these grids is 1e-13 to 1e-12 (bomd_test)
LAS="LASER_E0=0.05 LASER_OMEGA=0.057 LASER_NCYC=6 LASER_T0=100"
run() {  # dir mode env...
  local d=$1 m=$2; shift 2
  mkdir -p $d
  (cd $d && env "$@" BOMD_TOL=$TOL BOMD_MAXIT=400 $BIN $m > run.log 2>&1) &
}
run ff016 bomd H2P_NX=101 H2P_NY=101 H2P_NZ=121 H2P_HX=5.0 H2P_HY=5.0 H2P_HZ=6.0 H2P_SOFT=0.16 EH_REQ=2.30307836205565 BOMD_DT=0.5 BOMD_NT=6001
run ff032 bomd H2P_NX=61 H2P_NY=61 H2P_NZ=91 H2P_HX=6.0 H2P_HY=6.0 H2P_HZ=9.0 H2P_SOFT=0.32 EH_REQ=2.72824958655603 BOMD_DT=0.5 BOMD_NT=6001
run ff040 bomd H2P_NX=49 H2P_NY=49 H2P_NZ=73 H2P_HX=6.0 H2P_HY=6.0 H2P_HZ=9.0 H2P_SOFT=0.4 EH_REQ=2.94269408857997 BOMD_DT=0.5 BOMD_NT=12001
run las040 bomd-laser H2P_NX=81 H2P_NY=81 H2P_NZ=81 H2P_HX=10.0 H2P_HY=10.0 H2P_HZ=10.0 H2P_SOFT=0.4 EH_REQ=2.94444978440309 EH_DELTAR=0.0 $LAS BOMD_DT=0.5 BOMD_NT=3001
run las032 bomd-laser H2P_NX=101 H2P_NY=101 H2P_NZ=101 H2P_HX=10.0 H2P_HY=10.0 H2P_HZ=10.0 H2P_SOFT=0.32 EH_REQ=2.72929317423372 EH_DELTAR=0.0 $LAS BOMD_DT=0.5 BOMD_NT=3001
run las040_dt025 bomd-laser H2P_NX=81 H2P_NY=81 H2P_NZ=81 H2P_HX=10.0 H2P_HY=10.0 H2P_HZ=10.0 H2P_SOFT=0.4 EH_REQ=2.94444978440309 EH_DELTAR=0.0 $LAS BOMD_DT=0.25 BOMD_NT=6001
wait
for d in ff016 ff032 ff040 las040 las032 las040_dt025; do echo "== $d"; grep -A6 "^BOMD done" $d/run.log; done
