#!/bin/bash
#SBATCH -A 155485224926
#SBATCH -J h2p_e128p
#SBATCH -N 1
#SBATCH -n 1
#SBATCH -c 24
#SBATCH --mem=48G
#SBATCH --time=60
#SBATCH --output=/scratch/user/u.hc302684/h2p_rev/ens128/pilot_%j.out
source /etc/profile
module load intel/2023a
ulimit -s unlimited
export OMP_STACKSIZE=256M
export OMP_NUM_THREADS=4
export JOBSTART=$(date +%s) WALLTOT=3250
source /scratch/user/u.hc302684/h2p_rev/ens128/common.sh
echo "host $(hostname) $(date) nproc=$(env -u OMP_NUM_THREADS nproc) load=$(cut -d' ' -f1-3 /proc/loadavg)"
# lanes 1-5: production members m32..m36 (resumable)
for i in 32 33 34 35 36; do ( run_ec $i ) & done
# lane 6: equivalence and restart checks on member 00, then two BOMD partners
( cd $W && mkdir -p chk_cont chk_split
  c() { env $GRID $LAS MODE=ehrenfest-laser EH_MKRYLOV=8 EH_REQ=2.94444978 EH_DELTAR=0.26127139 EH_V0=-6.15097325e-04 EH_DT=0.05 EH_NT=$1 EH_CKPT=200 EH_NEN=200 EH_MASKW=2.0 $BIN ehrenfest-laser >> run.log 2>&1; }
  cd chk_cont && c 400; cd ..
  cd chk_split && c 200; rm -f ehrenfest.done; c 400; cd ..
  echo "checks done $(date)"
  run_bo 32; run_bo 33 ) &
wait
echo "end $(date)"
