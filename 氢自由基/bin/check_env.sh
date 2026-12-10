#!/bin/bash
# Run this first on the supercomputer (on a login node). It changes nothing; it reports what is available
# and runs ORCA for a few seconds on a hydrogen atom. Send the output back if something is unclear.
#   bash bin/check_env.sh
source "$(dirname "${BASH_SOURCE[0]}")/common.sh"
echo "== machine"
echo "host: $(hostname)    cores here: $(nproc 2>/dev/null)    memory here: $(free -g 2>/dev/null | awk '/^Mem/ {print $2 " GB"}')"
echo "== scheduler"
for c in sbatch squeue sinfo qsub qstat bsub bjobs; do command -v $c >/dev/null 2>&1 && echo "found: $c"; done
echo "the package would use: $(detect_scheduler)"
command -v sinfo >/dev/null 2>&1 && { echo "partitions (name, time limit, cores per node, memory per node in MB):"; sinfo -h -o "  %P %l %c %m" 2>/dev/null | sort -u | head -n 15; }
echo "== ORCA"
if type module >/dev/null 2>&1; then echo "modules that mention orca or openmpi:"; module avail 2>&1 | tr ' ' '\n' | grep -iE "orca|openmpi" | sort -u | head -n 20; fi
echo "orca program used by the package: ${ORCA:-NOT FOUND}"
command -v mpirun >/dev/null 2>&1 && echo "mpirun: $(command -v mpirun)  ($(mpirun --version 2>&1 | head -n 1))"
if [ -n "$ORCA" ]; then
  T="$ROOT/work/_check"; mkdir -p "$T"; cd "$T" || exit 1
  printf '! HF def2-SVP\n* xyz 0 2\nH 0 0 0\n*\n' > t.inp
  "$ORCA" t.inp > t.out 2>&1
  echo "version: $(grep -m1 'Program Version' t.out | sed 's/^ *//')"
  if is_done t.out; then echo "test run: OK"; else echo "test run: FAILED, last lines:"; tail -n 5 t.out; fi
  printf '! HF def2-SVP\n%%pal nprocs 2 end\n* xyz 0 1\nH 0 0 0\nH 0 0 0.74\n*\n' > p.inp
  "$ORCA" p.inp > p.out 2>&1
  if is_done p.out; then echo "parallel test run (2 processes): OK"; else echo "parallel test run: FAILED (ORCA needs its matching OpenMPI and must be called with its full path), last lines:"; tail -n 5 p.out; fi
else
  echo "Set ORCA or the module lines in config.sh. ORCA is free for academic use (orcaforum.kofo.mpg.de); the Linux"
  echo "package only has to be unpacked in the home directory, together with the OpenMPI version it was built for."
fi
echo "== package"
echo "species to compute: $(species_list | wc -l)    reactions: $(grep -vc '^#' "$ROOT/reactions.tsv")    level: $LEVEL"
echo "per job: $NPROCS cores, $MEM_GB GB, wall time $WALLTIME"
