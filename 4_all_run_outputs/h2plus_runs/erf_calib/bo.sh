#!/bin/bash
#SBATCH -p cpu
#SBATCH -N 1
#SBATCH -n 1
#SBATCH -c 16
#SBATCH --mem=24G
#SBATCH -t 03:00:00
module load intel/2023a
cd /scratch/user/u.hc302684/h2plus_runs/erf_calib
mkdir -p $TAG; cd $TAG
export OMP_NUM_THREADS=16 H2P_ERF=1
../../dev/h2plus_erf baseline
