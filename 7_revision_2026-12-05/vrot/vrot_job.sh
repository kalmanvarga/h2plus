#!/bin/bash
#SBATCH -J h2p_vrot
#SBATCH -A 155485224926
#SBATCH -p cpu
#SBATCH --ntasks=1 --cpus-per-task=6 --mem=24G
#SBATCH --time=40
#SBATCH -o /scratch/user/u.hc302684/h2p_rev/vrot/vrot_%j.out
source /etc/profile
module load GCC/13.3.0 SciPy-bundle/2024.05
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
cd /scratch/user/u.hc302684/h2p_rev/vrot || exit 1
echo "nproc $(env -u OMP_NUM_THREADS nproc) host $(hostname)"
P=vrot_electronic.py
time {
python $P 0.0  0.05       0:0:1        10 test_heplus.dat > log_test.txt 2>&1 &
python $P 0.40 0.1,0.05   0.8:10.4:0.4 12 vrot_a040.dat   > log_a040.txt 2>&1 &
python $P 0.32 0.1,0.05   0.8:10.4:0.4 12 vrot_a032.dat   > log_a032.txt 2>&1 &
python $P 0.16 0.05,0.025 0.8:8.0:0.4  10 vrot_a016.dat   > log_a016.txt 2>&1 &
python $P 0.0  0.05,0.025 1.0:7.4:0.4  10 vrot_coul.dat   > log_coul.txt 2>&1 &
python $P 0.40 0.05,0.025 2.8:10.4:7.6 15 check_a040.dat  > log_check.txt 2>&1 &
wait
}
tail -n 3 log_*.txt
