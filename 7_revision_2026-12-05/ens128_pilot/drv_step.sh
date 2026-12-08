#!/bin/bash
# one driver step on ACES: abnormal-end check, then submit if allowed. prints STATUS lines; "STOP ..." on any abnormal sign.
W=/scratch/user/u.hc302684/h2p_rev/ens128; C=/scratch/user/u.hc302684/wsem_f90/coord; cd $W
[ -f STOP ] && { echo "STOP file present"; exit 0; }
bad=$(sacct -u u.hc302684 -S 2026-12-05 -n -X -P -o JobID,JobName,State,Elapsed | awk -F'|' '$2 ~ /^h2p_e128/ && $3 !~ /COMPLETED|PENDING|RUNNING/ {print}')
[ -n "$bad" ] && { echo "STOP bad job state: $bad" | tee STOP; exit 0; }
x=$(grep -h -E ' exit [1-9]|Segmentation|forrtl|NaN|Killed|Traceback' logs/*.out pilot_*.out 2>/dev/null | head -3)
[ -n "$x" ] && { echo "STOP bad lane/log: $x" | tee STOP; exit 0; }
n=$(grep -h -E '^ *checkpoint' m*/run.log 2>/dev/null | awk '{for(i=1;i<=NF;i++) if($i=="norm=") {v=$(i+1); if (v<0.98 || v>1.0001) print}}' | head -2)
[ -n "$n" ] && { echo "STOP norm out of range: $n" | tee STOP; exit 0; }
ecleft=0; boleft=0
for i in $(seq 32 127); do [ -f m$i/ehrenfest.done ] || ecleft=$((ecleft+1)); [ -f bomd/m$i/done ] || boleft=$((boleft+1)); done
act=$(squeue -u u.hc302684 -h -n h2p_e128 | wc -l); tot=$(squeue -u u.hc302684 -h | wc -l)
used=$(sacct -u u.hc302684 -S 2026-12-05 -n -X -P -o JobName,Elapsed | awk -F'|' '$1 ~ /^h2p_e128/ {split($2,t,":"); s+=t[1]*3600+t[2]*60+t[3]} END{printf "%.1f", s*24/3600}')
echo "STATUS $(date +%H:%M) ec_left $ecleft bo_left $boleft active $act total $tot core_h_used $used"
[ $ecleft -eq 0 ] && [ $boleft -eq 0 ] && { echo ALLDONE; exit 0; }
work=$((ecleft*5400 + boleft*1000)); cap=$((act*6*3300))
[ $work -le $cap ] && { echo "enough queued"; exit 0; }
[ $act -ge 4 ] || [ $tot -gt 5 ] && { echo "queue full"; exit 0; }
awk -v u=$used -v a=$act 'BEGIN{exit !(u + (a+1)*21.7 > 1000)}' && { echo "STOP budget guard (used $used, active $act)" | tee STOP; exit 0; }
mkdir $C/sub.lock 2>/dev/null || { echo "sub.lock busy"; exit 0; }
echo "
## H2P ens128 production job (pre-registered $(date)): h2p_e128, 1x24 cores, 60 min, prod_job.sh, claims EC members m32..m127 (resume from checkpoint) then BOMD partners; max 21.7 core-h; core-h used before this job $used of 1060 campaign budget." >> $C/PAPER2.md
sbatch prod_job.sh; rc=$?
rmdir $C/sub.lock
[ $rc -ne 0 ] && { echo "STOP sbatch error rc=$rc" | tee STOP; }
