#!/bin/bash
# Submits N identical jobs. Each job runs one worker, and the workers share out the species among themselves.
#   bash bin/submit_all.sh 8        submit 8 jobs
#   bash bin/submit_all.sh 8 show   only write the job script and print it, submit nothing
# More jobs finish sooner; the total core-hours stay the same. Submitting again later is always safe: the new
# jobs continue what is not finished, including species whose job was killed at the wall time.
# A job for chosen species with other resources (the settings are written into the job script):
#   HAT_ONLY="id1 id2" HAT_NPROCS=8 HAT_MEM_GB=128 HAT_WALLTIME=72:00:00 HAT_PARTITION=bigmem bash bin/submit_all.sh 1
# The header lines below are the only site-specific part of the package and may be adapted to the cluster.
source "$(dirname "${BASH_SOURCE[0]}")/common.sh"
N=${1:-4}; MODE=${2:-submit}
S=$(detect_scheduler)
mkdir -p "$ROOT/work"
J="$ROOT/work/job.$S.$(date +%Y%m%d-%H%M%S).$$.sh"
{
  echo '#!/bin/bash -l'
  case "$S" in
    slurm)
      echo "#SBATCH --job-name=hat"
      echo "#SBATCH --nodes=1"
      echo "#SBATCH --ntasks=$NPROCS"
      echo "#SBATCH --time=$WALLTIME"
      echo "#SBATCH --output=$ROOT/work/job-%j.log"
      [ "$USE_MEM_DIRECTIVE" = 1 ] && echo "#SBATCH --mem=${MEM_GB}G"
      [ -n "$PARTITION" ] && echo "#SBATCH --partition=$PARTITION"
      [ -n "$ACCOUNT" ] && echo "#SBATCH --account=$ACCOUNT"
      ;;
    pbs)
      echo "#PBS -N hat"
      echo "#PBS -l nodes=1:ppn=$NPROCS"          # PBS Pro: replace by  #PBS -l select=1:ncpus=$NPROCS:mem=${MEM_GB}gb
      echo "#PBS -l walltime=$WALLTIME"
      echo "#PBS -j oe"
      echo "#PBS -o $ROOT/work/"
      [ "$USE_MEM_DIRECTIVE" = 1 ] && echo "#PBS -l mem=${MEM_GB}gb"
      [ -n "$PARTITION" ] && echo "#PBS -q $PARTITION"
      [ -n "$ACCOUNT" ] && echo "#PBS -A $ACCOUNT"
      ;;
    lsf)
      echo "#BSUB -J hat"
      echo "#BSUB -n $NPROCS"
      echo '#BSUB -R "span[hosts=1]"'
      echo "#BSUB -W $(( $(wall_seconds) / 3600 )):$(printf '%02d' $(( $(wall_seconds) % 3600 / 60 )))"
      echo "#BSUB -o $ROOT/work/job-%J.log"
      [ -n "$PARTITION" ] && echo "#BSUB -q $PARTITION"
      [ -n "$ACCOUNT" ] && echo "#BSUB -P $ACCOUNT"
      ;;
  esac
  # the worker must use the resources this job was given, also if config.sh is edited while the job waits in the queue
  echo "export HAT_NPROCS=$NPROCS HAT_MEM_GB=$MEM_GB HAT_WALLTIME=$WALLTIME HAT_LEVEL=$LEVEL"
  [ -n "${HAT_ONLY:-}" ] && echo "export HAT_ONLY=\"$HAT_ONLY\""
  [ -n "${HAT_ORCA:-}" ] && echo "export HAT_ORCA=\"$HAT_ORCA\""
  [ -n "${HAT_SCRATCH:-}" ] && echo "export HAT_SCRATCH=\"$HAT_SCRATCH\""
  echo "cd \"$ROOT\" || exit 1"
  echo "bash bin/worker.sh"
} > "$J"

echo "scheduler: $S    job script: $J"
if [ "$MODE" = show ]; then cat "$J"; rm -f "$J"; exit 0; fi
for i in $(seq 1 "$N"); do
  case "$S" in
    slurm) sbatch "$J" ;;
    pbs)   qsub "$J" ;;
    lsf)   bsub < "$J" ;;
    none)  nohup bash "$J" > "$ROOT/work/job-local-$i-$$.log" 2>&1 < /dev/null & echo "started local worker $i (pid $!)"; sleep 1 ;;
  esac
done
exit 0
