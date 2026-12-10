#!/bin/bash
# Progress of the whole calculation.
#   bash bin/status.sh              counts, failed species with the reason, the last lines of the log
#   bash bin/status.sh retry        clear all FAILED marks, the records of interrupted steps and all locks, so that the
#                                   next jobs try everything again that is not finished. ONLY when no job of this
#                                   package is running or queued: the locks of running species would be lost.
#   bash bin/status.sh retry <id> [<id> ...]   the same for the named failed species only; safe while jobs are running
source "$(dirname "${BASH_SOURCE[0]}")/common.sh"
if [ "$1" = retry ]; then
  shift
  if [ $# -eq 0 ]; then
    find "$ROOT/work" -maxdepth 2 \( -name FAILED -o -name WHY -o -name '*.killed' -o -name '*.started' \) -type f -delete 2>/dev/null
    rm -rf "$ROOT/work/locks"
    echo "All FAILED marks, records of interrupted steps and locks removed. Submit again with bin/submit_all.sh."
  else
    for id in "$@"; do
      if [ -f "$ROOT/work/$id/FAILED" ]; then
        rm -f "$ROOT/work/$id/FAILED" "$ROOT/work/$id/WHY" "$ROOT/work/$id"/*.killed "$ROOT/work/$id"/*.started
        echo "$id: marks removed; the next job that is submitted tries it again"
      else echo "$id: not marked as failed, nothing changed"; fi
    done
  fi
  exit 0
fi
total=0; done_=0; failed=0; running=0; stopped=0; flist=""; slist=""
while IFS="$TAB" read -r id heavy cls base; do
  total=$((total + 1))
  L="$ROOT/work/locks/$id"
  if   is_finished "$id";              then done_=$((done_ + 1))
  elif [ -f "$ROOT/work/$id/FAILED" ]; then failed=$((failed + 1)); flist="$flist $id"
  elif [ -d "$L" ]; then
    # a living worker renews "owner" every minute
    if [ -n "$(find "$L/owner" -mmin +"$STALE_MIN" 2>/dev/null)" ]; then stopped=$((stopped + 1)); slist="$slist $id"; else running=$((running + 1)); fi
  fi
done < <(species_list)
echo "level $LEVEL, up to $MAX_HEAVY non-hydrogen atoms"
echo "species: $total   finished: $done_   running: $running   interrupted: $stopped   failed: $failed   waiting: $((total - done_ - running - stopped - failed))"
if [ -n "$slist" ]; then
  echo "interrupted (their job ended while they were running; the next job that is submitted continues them):$slist"
fi
if [ -n "$flist" ]; then
  echo "failed:"
  for id in $flist; do
    bad=""
    for o in "$ROOT/work/$id"/*.out; do [ -f "$o" ] || continue; case "$o" in *.imag1.out|*.analytic_failed.out|*.mem[0-9]*.out) continue ;; esac; is_done "$o" || bad="$bad $(basename "$o" .out)"; done
    echo "  $id  (steps without normal termination:${bad:- none})"
    sed 's/^/      /' "$ROOT/work/$id/FAILED" 2>/dev/null
  done
fi
if [ -f "$ROOT/work/progress.log" ]; then echo "--- last lines of work/progress.log"; tail -n 8 "$ROOT/work/progress.log"; fi
[ "$done_" -eq "$total" ] && echo "ALL SPECIES FINISHED"
exit 0
