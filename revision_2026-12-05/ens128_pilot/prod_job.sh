#!/bin/bash
#SBATCH -A 155485224926
#SBATCH -J h2p_e128
#SBATCH -N 1
#SBATCH -n 1
#SBATCH -c 24
#SBATCH --mem=48G
#SBATCH --time=60
#SBATCH --output=/scratch/user/u.hc302684/h2p_rev/ens128/logs/prod_%j.out
source /etc/profile
module load intel/2023a
ulimit -s unlimited
export OMP_STACKSIZE=256M OMP_NUM_THREADS=4 OMP_PROC_BIND=spread OMP_PLACES=cores
export JOBSTART=$(date +%s) WALLTOT=3300
source /scratch/user/u.hc302684/h2p_rev/ens128/common.sh
mkdir -p $W/claims
echo "host $(hostname) $(date) nproc=$(env -u OMP_NUM_THREADS nproc) load=$(cut -d' ' -f1-3 /proc/loadavg) bin $(md5sum $BIN | cut -c1-8)"
claim() {  # kind  -> prints idx
  local k=$1 i
  for i in $(seq 32 127); do
    if [ $k = ec ]; then [ -f $W/m$i/ehrenfest.done ] && continue; else [ -f $W/bomd/m$i/done ] && continue; fi
    mkdir $W/claims/$k$i 2>/dev/null && { echo $i; return; }
  done
}
lane() {
  while [ $(left) -gt 400 ]; do
    i=$(claim ec); if [ -n "$i" ]; then run_ec $i; rmdir $W/claims/ec$i; continue; fi
    if [ $(left) -gt 1800 ]; then j=$(claim bo); if [ -n "$j" ]; then run_bo $j; rmdir $W/claims/bo$j; continue; fi; fi
    break
  done
}
for l in 1 2 3 4 5 6; do lane & sleep 2; done
wait
echo "end $(date)"
