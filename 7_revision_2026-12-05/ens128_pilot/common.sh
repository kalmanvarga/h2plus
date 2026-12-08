# sourced by the campaign job scripts. Production environment of ens_M2 (members) and bomd_ens.slurm (BOMD).
W=/scratch/user/u.hc302684/h2p_rev/ens128
BIN=/scratch/user/u.hc302684/h2p_rev/h2plus_td
LAS="LASER_E0=0.05 LASER_OMEGA=0.057 LASER_NCYC=6 LASER_T0=100"
GRID="H2P_NX=81 H2P_NY=81 H2P_NZ=81 H2P_HX=10.0 H2P_HY=10.0 H2P_HZ=10.0 H2P_SOFT=0.4"
ic() { awk -v i=$(printf %02d $1) '$1==i {print $2, $3}' $W/ens_params.txt; }   # dR v0
left() { echo $(( ${WALLTOT:-3250} - ( $(date +%s) - ${JOBSTART:-$(date +%s)} ) )); }
run_ec() {   # idx  (resumes from ehrenfest.chk if present; skips if done)
  local i=$1; read dR v < <(ic $i); mkdir -p $W/m$i; cd $W/m$i || return 1
  [ -f ehrenfest.done ] && { echo "m$i done"; return 0; }
  env $GRID $LAS MODE=ehrenfest-laser EH_MKRYLOV=8 EH_REQ=2.94444978 EH_DELTAR=$dR EH_V0=$v EH_DT=0.05 EH_NT=30000 EH_CKPT=2000 EH_NEN=200 EH_MASKW=2.0 EH_WALL=$(left) $BIN ehrenfest-laser >> run.log 2>&1
  echo "m$i exit $? $(date)"
}
run_bo() {   # idx
  local i=$1; read dR v < <(ic $i); mkdir -p $W/bomd/m$i; cd $W/bomd/m$i || return 1
  [ -f done ] && { echo "bomd m$i done"; return 0; }
  env $GRID $LAS EH_REQ=2.94444978440309 EH_DELTAR=$dR EH_V0=$v BOMD_DT=0.5 BOMD_NT=3001 BOMD_TOL=2e-12 BOMD_MAXIT=400 $BIN bomd-laser > run.log 2>&1 && touch done
  echo "bomd m$i exit $? $(date)"
}
