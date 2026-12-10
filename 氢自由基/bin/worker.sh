#!/bin/bash
# One worker: takes species that nobody has taken yet, one after another, until none is left.
# Any number of workers can run at the same time (one per job).
#   - A lock directory marks a species as taken; the worker renews the file "owner" in it every minute.
#   - When a job is killed (wall time, node failure) the renewals stop. A worker that sees no renewal for
#     STALE_MIN minutes of its own clock takes the species over and continues with the unfinished steps.
#     Before every new species the list is searched from the top, so interrupted species are resumed early
#     in the life of a new job.
#   - Derived species start as soon as their base species has an optimized geometry.
#   - A worker with nothing left to do ends; it does not wait for species that other workers are computing.
source "$(dirname "${BASH_SOURCE[0]}")/common.sh"
mkdir -p "$ROOT/work/locks"
me="$(hostname) pid $$ job ${SLURM_JOB_ID:-${PBS_JOBID:-${LSB_JOBID:-none}}}"
echo "$(date '+%F %T')  worker started on $me, ORCA=$ORCA, level $LEVEL, $NPROCS cores, $MEM_GB GB" >> "$ROOT/work/progress.log"
# Before any species is touched: does ORCA run inside this job, also in parallel? If not, the worker ends here with a
# clear message, instead of marking one species after the other as failed.
pre="$ROOT/work/_preflight/$(hostname).$$"; mkdir -p "$pre"
( cd "$pre" && printf '! HF def2-SVP\n%%pal nprocs 2 end\n* xyz 0 1\nH 0 0 0\nH 0 0 0.74\n*\n' > p.inp && "${ORCA:-orca}" p.inp > p.out 2>&1 < /dev/null )
if ! is_done "$pre/p.out"; then
  echo "$(date '+%F %T')  worker on $me: ORCA DOES NOT RUN INSIDE THIS JOB (see $pre/p.out); nothing was started. Fix setup_env or ORCA in config.sh." | tee -a "$ROOT/work/progress.log"
  exit 1
fi
rm -rf "$pre"
# Disk space, for the record. With SCRATCH: remove what killed jobs of this user left behind on this node; a directory
# older than the wall time cannot belong to a living job.
free() { df -Pk "$1" 2>/dev/null | awk 'NR == 2 { printf "%.0f GB", $4 / 1048576 }'; }
if [ -n "${SCRATCH:-}" ] && [ -d "$SCRATCH" ] && [ -w "$SCRATCH" ]; then
  find "$SCRATCH" -maxdepth 1 -type d -name "hat_${USER:-user}_*" -mmin +$(( $(wall_seconds) / 60 + 60 )) -exec rm -rf {} + 2>/dev/null
  echo "$(date '+%F %T')  worker on $me: free space $(free "$ROOT") in the package directory, $(free "$SCRATCH") in SCRATCH=$SCRATCH" >> "$ROOT/work/progress.log"
else
  [ -n "${SCRATCH:-}" ] && echo "$(date '+%F %T')  worker on $me: SCRATCH=$SCRATCH is not a writable directory on this node; ORCA runs in the package directory" >> "$ROOT/work/progress.log"
  echo "$(date '+%F %T')  worker on $me: free space $(free "$ROOT") in the package directory (ORCA's temporary files go there)" >> "$ROOT/work/progress.log"
fi
declare -A seen_stamp seen_at finished inlist notready
IDS=(); CLS=(); BASE=()
while IFS="$TAB" read -r id heavy cls base; do IDS+=("$id"); CLS+=("$cls"); BASE+=("$base"); inlist[$id]=1; done < <(species_list)
stamp() { date -r "$1/owner" +%s 2>/dev/null || date -r "$1" +%s 2>/dev/null || echo gone; }

take() {      # take <id>: succeeds if this worker now holds the lock of the species
  local L="$ROOT/work/locks/$1" s
  if mkdir "$L" 2>/dev/null; then echo "$me  $(date '+%F %T')" > "$L/owner"; return 0; fi
  s=$(stamp "$L")
  if [ "${seen_stamp[$1]:-}" != "$s" ]; then seen_stamp[$1]=$s; seen_at[$1]=$SECONDS; return 1; fi   # alive, or seen for the first time
  [ $((SECONDS - ${seen_at[$1]})) -lt $((STALE_MIN * 60)) ] && return 1
  # No renewal for STALE_MIN minutes. Only one worker may take over: the one that can create "takeover".
  mkdir "$L/takeover" 2>/dev/null || return 1
  if [ "$(stamp "$L")" != "$s" ]; then rmdir "$L/takeover" 2>/dev/null; unset "seen_stamp[$1]"; return 1; fi   # somebody else was faster
  echo "$(date '+%F %T')  $1  taken over from a worker that stopped ($(head -n 1 "$L/owner" 2>/dev/null))" >> "$ROOT/work/progress.log"
  echo "$me  $(date '+%F %T')" > "$L/owner"
  rmdir "$L/takeover" 2>/dev/null
  unset "seen_stamp[$1]"
  return 0
}

pick() {      # sets PICK to the next species for this worker; fails if there is none at the moment
  local i id base
  locked=0; nogeom=0; PICK=""
  for i in "${!IDS[@]}"; do
    id=${IDS[$i]}
    [ -n "${finished[$id]:-}" ] && continue
    if is_finished "$id" || [ -f "$ROOT/work/$id/FAILED" ]; then finished[$id]=1; continue; fi
    if [ "${CLS[$i]}" = derived ]; then
      base=${BASE[$i]}
      if [ ! -f "$ROOT/work/$base/GEOM_OK" ]; then
        if [ -f "$ROOT/work/$base/FAILED" ]; then
          mkdir -p "$ROOT/work/$id"; echo "$(date '+%F %T')  the base species $base has no optimized geometry" > "$ROOT/work/$id/FAILED"; finished[$id]=1
        elif [ -z "${inlist[$base]:-}" ]; then finished[$id]=1          # its base species is not part of this run: nothing to wait for
        else nogeom=$((nogeom + 1)); fi
        continue
      fi
    fi
    if take "$id"; then PICK=$id; return 0; fi
    locked=$((locked + 1))
  done
  return 1
}

n=0; idle_since=-1
while :; do
  if pick; then
    id=$PICK; L="$ROOT/work/locks/$id"; idle_since=-1
    mkdir -p "$ROOT/work/$id"            # the file ALIVE in it is renewed every minute; its old time stamp tells how long an interrupted step had run
    ( while kill -0 $$ 2>/dev/null; do sleep 60; [ -d "$L" ] || exit 0; echo "$me  $(date '+%F %T')" > "$L/owner"; touch "$ROOT/work/$id/ALIVE"; done ) < /dev/null > /dev/null 2>&1 &
    hb=$!
    bash "$ROOT/bin/run_species.sh" "$id" < /dev/null; rc=$?        # ORCA must not read the input of this script
    kill "$hb" 2>/dev/null; wait "$hb" 2>/dev/null
    # The script of the species was itself stopped by a signal. If the scheduler is ending the job, this worker is
    # stopped within a minute as well, and another job takes the species over later. If not, it is recorded as failed.
    [ "$rc" -ge 128 ] && sleep "${KILL_WAIT:-90}"
    case $rc in
      0) touch "$ROOT/work/$id/$DONE_MARK"; n=$((n + 1)) ;;
      3) rm -rf "$L"; notready[$id]=$(( ${notready[$id]:-0} + 1 ))                 # base species not ready after all
         if [ "${notready[$id]}" -lt 5 ]; then sleep 60; continue; fi
         echo "$(date '+%F %T')  the geometry of the base species is missing" > "$ROOT/work/$id/FAILED" ;;
      4) echo "$(date '+%F %T')  the base species failed" > "$ROOT/work/$id/FAILED" ;;
      *) { echo "$(date '+%F %T')  see the .out files in work/$id (exit code $rc)"; cat "$ROOT/work/$id/WHY" 2>/dev/null; } > "$ROOT/work/$id/FAILED" ;;
    esac
    finished[$id]=1
    rm -rf "$L"
    continue
  fi
  [ "$locked" -eq 0 ] && [ "$nogeom" -eq 0 ] && break                             # everything is finished or failed
  # Nothing to do at the moment. Wait for base species whose geometry is being optimized, or long enough to notice a
  # lock whose owner has stopped. A species that another living worker is computing is not waited for.
  [ "$idle_since" -lt 0 ] && idle_since=$SECONDS
  lim=$(( (STALE_MIN + ${IDLE_EXTRA_MIN:-5}) * 60 )); [ "$nogeom" -gt 0 ] && lim=$(( ${WAIT_GEOM_MIN:-180} * 60 ))
  [ $((SECONDS - idle_since)) -ge "$lim" ] && break
  sleep 60
done
echo "$(date '+%F %T')  worker on $me finished after $n species ($locked still held by other workers, $nogeom waiting for a geometry)" >> "$ROOT/work/progress.log"
