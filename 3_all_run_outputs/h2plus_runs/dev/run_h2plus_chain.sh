#!/bin/bash
# Generic H2+ job: sbatch --chdir=<rundir> --export=ALL,MODE=<ehrenfest|ehrenfest-laser|fourd>,... run_h2plus_chain.sh
# Restartable: the Ehrenfest modes stop cleanly with a checkpoint shortly before the time limit;
# submit a dependent copy of this job (afterany) and it resumes, or exits at once if ehrenfest.done exists.
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=16
#SBATCH --mem=64G
#SBATCH --time=24:00:00
#SBATCH --output=%x_%j.out
module load intel/2023a
ulimit -s unlimited
export OMP_NUM_THREADS=${SLURM_CPUS_PER_TASK} OMP_PROC_BIND=spread OMP_PLACES=cores OMP_STACKSIZE=256M
B=/scratch/user/u.hc302684/h2plus_runs/dev
export EH_WALL=${EH_WALL:-84000}      # s; checkpoint and exit before the 24 h limit
echo "host $(hostname)  $(date)  mode=$MODE"
${BIN:-$B/h2plus} $MODE
echo "exit $?  $(date)"
if [ -f ehrenfest.done ] && [ ! -f ehrenfest_analysis.txt ]; then
  module purge; module load GCC/13.3.0 SciPy-bundle/2024.05
  python3 $B/analyze_ehrenfest.py .
fi
if [ -f fourd_td.done ] && [ ! -f fourd_td_analysis.txt ]; then
  module purge; module load GCC/13.3.0 SciPy-bundle/2024.05
  python3 $B/analyze_fourd_td.py . ${EHR_DIR:+--ehr $EHR_DIR}
fi
