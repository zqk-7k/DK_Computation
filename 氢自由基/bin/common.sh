#!/bin/bash
# Shared by the other scripts: finds the package directory, reads config.sh, locates ORCA.
ROOT="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
# shellcheck disable=SC1091
source "$ROOT/config.sh"
# The environment can override config.sh (for tests, and for single jobs with other resources, see submit_all.sh):
# HAT_ORCA, HAT_NPROCS, HAT_MEM_GB, HAT_LEVEL, HAT_SCHEDULER, HAT_WALLTIME, HAT_PARTITION, HAT_SCRATCH, HAT_ONLY.
[ -n "$HAT_ORCA" ] && ORCA="$HAT_ORCA"
NPROCS=${HAT_NPROCS:-$NPROCS}; MEM_GB=${HAT_MEM_GB:-$MEM_GB}; LEVEL=${HAT_LEVEL:-$LEVEL}; SCHEDULER=${HAT_SCHEDULER:-$SCHEDULER}
WALLTIME=${HAT_WALLTIME:-$WALLTIME}; PARTITION=${HAT_PARTITION:-$PARTITION}; SCRATCH=${HAT_SCRATCH:-${SCRATCH:-}}
ONLY=${HAT_ONLY:-${ONLY:-}}
[ -z "$ONLY" ] && [ -f "$ROOT/work/ONLY" ] && ONLY="$(cat "$ROOT/work/ONLY")"      # written by bin/selftest.sh
setup_env
[ -n "$ORCA" ] || ORCA="$(command -v orca 2>/dev/null || true)"
MEM_MB=$((MEM_GB * 1024))
TAB="$(printf '\t')"
STALE_MIN=${STALE_MIN:-20}       # a lock that was not renewed for this many minutes belongs to a job that was killed

is_done() { [ -f "$1" ] && grep -q "ORCA TERMINATED NORMALLY" "$1"; }

# A species is finished when the mark of the current level is there: DONE (LEVEL=full) or DONE_dft (LEVEL=dft).
# A species finished at the level dft is taken up again when the level is full; its finished steps are skipped.
DONE_MARK=DONE; [ "$LEVEL" = dft ] && DONE_MARK=DONE_dft
is_finished() { [ -f "$ROOT/work/$1/DONE" ] || [ -f "$ROOT/work/$1/$DONE_MARK" ]; }

# WALLTIME (H:M:S or D-H:M:S) in seconds; 48 hours if it cannot be read
wall_seconds() {
  local w=$WALLTIME d=0 h=0 mi=0 s=0 t
  case "$w" in *-*) d=${w%%-*}; w=${w#*-} ;; esac
  IFS=: read -r h mi s <<< "$w"
  t=$(( 10#${d:-0} * 86400 + 10#${h:-0} * 3600 + 10#${mi:-0} * 60 + 10#${s:-0} )) 2>/dev/null
  [ "${t:-0}" -gt 0 ] 2>/dev/null && echo "$t" || echo 172800
}

# id, heavy-atom count, class and base species of every species that is to be computed: main species first (the
# largest first, or the smallest first), then the derived species. ONLY="id1 id2 ..." restricts the list (self-test).
species_list() {
  awk -F'\t' -v mx="$MAX_HEAVY" -v only=" $ONLY " '$1 !~ /^#/ && $5 <= mx && (only == "  " || index(only, " " $1 " ")) { print $1 "\t" $5 "\t" $7 "\t" $8 "\t" ($7 == "derived" ? 1 : 0) }' "$ROOT/species.tsv" |
  if [ "$ORDER" = small_first ]; then sort -s -t"$TAB" -k5,5n -k2,2n; else sort -s -t"$TAB" -k5,5n -k2,2nr; fi | cut -f1-4
}

detect_scheduler() {
  if [ -n "$SCHEDULER" ]; then echo "$SCHEDULER"; return; fi
  if command -v sbatch >/dev/null 2>&1; then echo slurm
  elif command -v bsub >/dev/null 2>&1; then echo lsf
  elif command -v qsub >/dev/null 2>&1; then echo pbs
  else echo none; fi
}
