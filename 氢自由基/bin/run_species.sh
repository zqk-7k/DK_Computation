#!/bin/bash
# Runs all calculation steps of one species in work/<id>/. Finished steps are skipped, so it can be restarted.
#   bash bin/run_species.sh <species id>
# Exit codes: 0 all steps done, 1 a step failed, 2 wrong call, 3 not ready yet (the base species of a derived
# species has no optimized geometry yet), 4 the base species failed.
#
# Steps of a main species (see METHODS.md for the reasons):
#   c1..cN   r2SCAN-3c optimization of every starting conformer; the lowest one is kept
#   optfreq  r2SCAN-3c, CPCM water, tight optimization and frequencies: geometry, thermal correction
#   tz, smd  wB97M-V/def2-TZVPP in the gas phase and in SMD water: solvation free energy
#   tzd, smdd  the same with ma-def2-TZVPP (diffuse functions): for the stepwise electron/proton-transfer corners
#   epr      PBE0/EPR-II in CPCM water, radicals only: g tensor, hyperfine couplings, spin density
#   mp2tz, mp2qz  RI-MP2 with def2-TZVPP and def2-QZVPP: basis-set correction
#   cc       DLPNO-CCSD(T)/def2-TZVPP, TightPNO (ccn = NormalPNO, only if TightPNO cannot be run)
#   can, ccqz  canonical CCSD(T)/def2-TZVPP and DLPNO-CCSD(T)/def2-QZVPP for the smallest species: checks
# A derived species (class "derived" in species.tsv) gets optfreq, tzd and smdd only.
#
# What happens when something goes wrong:
#   - a step that ran out of memory is repeated with fewer processes (more memory for each);
#   - an optimization that was interrupted continues from its last geometry;
#   - a step that was running when its job ended (wall time) is started again by another job. If it had used
#     80 % of the wall time, or after the fourth time, it is not started again and the species is marked as
#     failed, with the reason in work/<id>/WHY.
source "$(dirname "${BASH_SOURCE[0]}")/common.sh"
id="$1"
line=$(awk -F'\t' -v id="$id" '$1 == id' "$ROOT/species.tsv")
[ -n "$line" ] || { echo "unknown species: $id"; exit 2; }
[ -n "$ORCA" ] && [ -f "$ORCA" ] || { echo "ORCA not found; edit config.sh"; exit 2; }
IFS=$'\t' read -r _ q m nat heavy formula cls base nconf elements _ <<< "$line"
W="$ROOT/work/$id"; mkdir -p "$W"; cd "$W" || exit 2
rm -f WHY
LAST_ALIVE=$(date -r ALIVE +%s 2>/dev/null)      # when the previous worker on this species was last alive (renewed every minute)
log() { echo "$(date '+%F %T')  $*" >> "$ROOT/work/progress.log"; }
ORCA_DIR="$(dirname "$ORCA")"

# Very small molecules cannot use many processes: the coupled-cluster program stops when there are more
# processes than electron pairs (H2 has one pair).
np=$NPROCS
[ "$heavy" -le 4 ] && [ "$np" -gt 8 ] && np=8
[ "$heavy" -le 2 ] && [ "$np" -gt 4 ] && np=4
[ "$heavy" -le 1 ] && [ "$np" -gt 2 ] && np=2
[ "$heavy" -eq 0 ] && np=1
mc=$((MEM_MB * 3 / 4 / np)); [ "$mc" -gt 8000 ] && mc=8000

# run_orca name processes maxcore "keywords" "geometry line" [file with lines before the geometry] [file with lines after it]
KILLED9=0; REFUSED=0; WALL_S=$(wall_seconds)
run_orca() {
  local name=$1 p=$2 c=$3 kw=$4 geom=$5 pre=${6:-} post=${7:-} st k t1 t2 el longest
  REFUSED=0
  is_done "$name.out" && return 0
  # The mark "$name.started" is still there: the job ended while this step was running. How long it had been
  # running then follows from the time stamp that the worker renewed every minute (file ALIVE, read at the start).
  if [ -f "$name.started" ]; then
    el=0; t1=$(date -r "$name.started" +%s 2>/dev/null); t2=$LAST_ALIVE
    [ -n "$t1" ] && [ -n "$t2" ] && [ "$t2" -gt "$t1" ] && el=$((t2 - t1))
    echo "$el" >> "$name.killed"; rm -f "$name.started"
  fi
  if [ -f "$name.killed" ]; then
    k=$(grep -c . "$name.killed"); longest=$(sort -n "$name.killed" | tail -n 1)
    if [ "$longest" -ge $((WALL_S * 8 / 10)) ]; then
      echo "the step $name ran for $((longest / 3600)) hours and was not finished when its job ended: it does not fit into the wall time of one job ($WALLTIME). Give the job a longer wall time, or more cores and memory, in config.sh or for a job of its own (see AGENTS.md); then: bash bin/status.sh retry $id" >> WHY
      REFUSED=1
    elif [ "$k" -ge "${MAX_KILLED:-4}" ]; then
      echo "the job ended $k times while the step $name was running (after at most $((longest / 60)) minutes). Find the reason in the scheduler's messages (memory limit of the job?); then: bash bin/status.sh retry $id" >> WHY
      REFUSED=1
    fi
    if [ "$REFUSED" = 1 ]; then log "$name  not started again: its job ended $k time(s) while this step was running, see work/$id/WHY"; return 1; fi
  fi
  rm -f "$name".gbw "$name".ges "$name"*.tmp* 2>/dev/null
  { echo "! $kw"; echo "%pal nprocs $p end"; echo "%maxcore $c"
    [ -n "$pre" ] && cat "$pre"; echo "$geom"; [ -n "$post" ] && cat "$post"; } > "$name.inp"
  echo "$(date '+%F %T')  np $p maxcore $c" > "$name.started"
  local t0=$SECONDS ok=no sd="" gfile f
  # With SCRATCH set, ORCA runs in a directory of its own on the node-local disk, where its temporary files (tens of
  # GB in the large coupled-cluster steps) do not load the shared file system. The output is still written here.
  if [ -n "${SCRATCH:-}" ] && [ -d "$SCRATCH" ] && [ -w "$SCRATCH" ]; then
    sd="$SCRATCH/hat_${USER:-user}_${id}_${name}_$$"; gfile=$(echo "$geom" | awk '{print $5}')
    if ! { mkdir -p "$sd" && cp "$name.inp" "$sd/" && { [ -z "$gfile" ] || [ ! -f "$gfile" ] || cp "$gfile" "$sd/"; }; } 2>/dev/null; then rm -rf "$sd"; sd=""; fi
  fi
  if [ -n "$sd" ]; then
    ( cd "$sd" && "$ORCA" "$name.inp" > "$W/$name.out" 2>&1 < /dev/null ); st=$?
    # what later steps and the collection of the results need comes back; everything else goes with the directory
    for f in "$sd/$name.xyz" "$sd/${name}_trj.xyz" "$sd/$name.hess" "$sd"/*.cube; do [ -f "$f" ] && cp "$f" "$W/"; done
    case "$name" in *_optfreq|*_smd|*_epr) [ -f "$sd/$name.gbw" ] && cp "$sd/$name.gbw" "$W/" ;; esac
    rm -rf "$sd"
  else
    "$ORCA" "$name.inp" > "$name.out" 2>&1 < /dev/null; st=$?
    # large files that nothing needs later; the orbitals of three steps are kept for later analyses
    rm -f "$name".densities "$name".densitiesinfo "$name".loc "$name".qro "$name".uno "$name".unso "$name".ges 2>/dev/null
    case "$name" in *_optfreq|*_smd|*_epr) ;; *) rm -f "$name".gbw 2>/dev/null ;; esac
  fi
  KILLED9=0
  if ! is_done "$name.out"; then
    case $st in 129|130|137|143)
      # ORCA was stopped by a signal. If the scheduler is ending the job, this script is stopped within a minute
      # as well and the mark stays behind. If it is still alive after that, only ORCA was stopped: by the memory
      # limit of the job (signal 9) or by hand.
      sleep "${KILL_WAIT:-90}"; [ "$st" -eq 137 ] && KILLED9=1 ;;
    esac
  fi
  rm -f "$name.started"
  is_done "$name.out" && ok=yes
  log "$name  $((SECONDS - t0)) s  ok=$ok  (np $p, maxcore $c)"
  rm -f "$name"*.tmp* 2>/dev/null
  [ "$ok" = yes ]
}
MEMSIG='increase MaxCore|[Nn]ot enough memory|[Oo]ut of memory|bad_alloc|Cannot allocate memory|oom-kill|exited on signal 9'
memfail() { [ "$KILLED9" = 1 ] || grep -qE "$MEMSIG" "$1.out" 2>/dev/null; }
# step: like run_orca, and once more with half the processes when the memory was not enough
step() {
  local name=$1 p=$2 c=$3; shift 3
  run_orca "$name" "$p" "$c" "$@" && return 0
  [ "$REFUSED" = 1 ] && return 1
  memfail "$name" && [ "$p" -gt 1 ] || return 1
  mv -f "$name.out" "$name.mem1.out" 2>/dev/null
  p=$(( (p + 1) / 2 )); c=$((MEM_MB * 3 / 4 / p)); [ "$c" -gt 24000 ] && c=24000
  log "$name  the memory was not enough; once more with $p processes"
  run_orca "$name" "$p" "$c" "$@"
}
fspe() { grep "FINAL SINGLE POINT ENERGY" "$1" 2>/dev/null | tail -n 1 | awk '{print $NF}'; }

cat > geom.blk <<'EOF'
%geom
  MaxIter 500
end
EOF
cat > smd.blk <<'EOF'
%cpcm
  smd true
  SMDsolvent "water"
end
EOF
# last_frame <trajectory file> <output file>: the last complete geometry of an optimization that did not finish
last_frame() {
  [ -s "$1" ] || return 1
  awk -v n="$nat" -v out="$2" '{ l[NR] = $0 }
    END { f = int(NR / (n + 2)); if (f < 1) exit 1; s = (f - 1) * (n + 2); if (l[s + 1] + 0 != n) exit 1
          for (i = 1; i <= n + 2; i++) print l[s + i] > out }' "$1"
}

OPTKW="r2SCAN-3c TightOpt Freq DefGrid3 TightSCF CPCM(Water)"
optfreq() {     # optfreq <start geometry file>: optimization and frequencies, with repairs
  local start=$1
  if ! is_done "${id}_optfreq.out"; then
    [ -f "${id}_optfreq.imag1.out" ] && [ -f "${id}_start2.xyz" ] && start="${id}_start2.xyz"    # the second optimization, see below
    if [ -f "${id}_optfreq.out" ] && last_frame "${id}_optfreq_trj.xyz" "${id}_restart.xyz"; then
      start="${id}_restart.xyz"; log "${id}_optfreq  continues from the last geometry of the run that did not finish"
    fi
    if ! step "${id}_optfreq" "$np" "$mc" "$OPTKW" "* xyzfile $q $m $start" geom.blk; then
      # ORCA 5 has no analytic second derivatives for this functional: numerical frequencies instead
      if grep -qiE "numfreq|analytic.*(hessian|frequenc)|not (yet )?(available|implemented)" "${id}_optfreq.out" 2>/dev/null; then
        if [ -f "${id}_optfreq.xyz" ]; then cp "${id}_optfreq.xyz" "${id}_restart.xyz"; start="${id}_restart.xyz"; fi
        mv "${id}_optfreq.out" "${id}_optfreq.analytic_failed.out"
        step "${id}_optfreq" "$np" "$mc" "${OPTKW/ Freq / NumFreq }" "* xyzfile $q $m $start" geom.blk
      fi
    fi
  fi
  if ! { is_done "${id}_optfreq.out" && [ -f "${id}_optfreq.xyz" ]; }; then
    # the second optimization (after an imaginary frequency) failed: keep the result of the first one
    if [ "$REFUSED" != 1 ] && is_done "${id}_optfreq.imag1.out" && [ -f "${id}_optfreq.imag1.xyz" ]; then
      for e in out xyz hess; do [ -f "${id}_optfreq.imag1.$e" ] && cp "${id}_optfreq.imag1.$e" "${id}_optfreq.$e"; done
      log "${id}  the optimization from the displaced geometry failed; the first result is kept"
    else return 1; fi
  fi
  # An imaginary frequency means a saddle point: step along that mode once and optimize again.
  local nim; nim=$(grep -c "imaginary mode" "${id}_optfreq.out")
  if [ "$nim" -gt 0 ] && [ ! -f "${id}_optfreq.imag1.out" ]; then
    local mode pv; mode=$(grep "imaginary mode" "${id}_optfreq.out" | head -n 1 | awk '{sub(":", "", $1); print $1}')
    pv=$(ls "$ORCA_DIR"/orca_pltvib* 2>/dev/null | head -n 1)
    if [ -n "$pv" ] && [ -f "${id}_optfreq.hess" ]; then
      "$pv" "${id}_optfreq.hess" "$mode" > pltvib.log 2>&1 < /dev/null
      local vf; vf=$(ls "${id}_optfreq.hess".v*.xyz 2>/dev/null | head -n 1)
      if [ -n "$vf" ]; then
        # take the frame that is farthest from the first one
        awk -v n="$nat" '{ f = int((NR - 1) / (n + 2)); r = (NR - 1) % (n + 2); if (r >= 2) { k = r - 2; x[f, k] = $2; y[f, k] = $3; z[f, k] = $4; el[k] = $1; nf = f } }
          END { best = 0; bd = -1; for (f = 1; f <= nf; f++) { d = 0; for (k = 0; k < n; k++) d += (x[f,k]-x[0,k])^2 + (y[f,k]-y[0,k])^2 + (z[f,k]-z[0,k])^2; if (d > bd) { bd = d; best = f } }
                print n; print "displaced along the imaginary mode"; for (k = 0; k < n; k++) printf "%s %s %s %s\n", el[k], x[best,k], y[best,k], z[best,k] }' "$vf" > "${id}_start2.xyz"
        for e in out xyz hess; do [ -f "${id}_optfreq.$e" ] && mv "${id}_optfreq.$e" "${id}_optfreq.imag1.$e"; done
        rm -f "${id}_optfreq_trj.xyz"
        log "${id}  $nim imaginary mode(s), optimizing again from a displaced geometry"
        if ! step "${id}_optfreq" "$np" "$mc" "$OPTKW" "* xyzfile $q $m ${id}_start2.xyz" geom.blk || [ ! -f "${id}_optfreq.xyz" ]; then
          [ "$REFUSED" = 1 ] && return 1
          for e in out xyz hess; do [ -f "${id}_optfreq.imag1.$e" ] && cp "${id}_optfreq.imag1.$e" "${id}_optfreq.$e"; done   # keep the first result
          log "${id}  the optimization from the displaced geometry failed; the first result is kept"
        fi
      fi
    fi
  fi
  is_done "${id}_optfreq.out" && [ -f "${id}_optfreq.xyz" ]
}

# ---------------------------------------------------------------- a single atom (the hydrogen atom)
if [ "$nat" -eq 1 ]; then
  [ -f "$id.xyz" ] || cp "$ROOT/xyz/$id.c1.xyz" "$id.xyz"
  G0="* xyzfile $q $m $id.xyz"; rc=0
  run_orca "${id}_hftz" 1 "$mc" "HF def2-TZVPP TightSCF" "$G0" || rc=1
  run_orca "${id}_hfqz" 1 "$mc" "HF def2-QZVPP TightSCF" "$G0" || rc=1
  run_orca "${id}_tz"   1 "$mc" "wB97M-V def2-TZVPP TightSCF" "$G0" || rc=1
  run_orca "${id}_tzd"  1 "$mc" "wB97M-V ma-def2-TZVPP TightSCF" "$G0" || rc=1
  exit $rc
fi

# ---------------------------------------------------------------- a derived species (corner of a square scheme)
if [ "$cls" = derived ]; then
  B="$ROOT/work/$base/${base}_optfreq.xyz"
  if [ ! -f "$ROOT/work/$base/GEOM_OK" ] || [ ! -f "$B" ]; then [ -f "$ROOT/work/$base/FAILED" ] && exit 4; exit 3; fi
  [ -f "${id}_start.xyz" ] || cp "$B" "${id}_start.xyz"
  optfreq "${id}_start.xyz" || { log "${id}  geometry step failed"; exit 1; }
  G="* xyzfile $q $m ${id}_optfreq.xyz"; rc=0
  step "${id}_tzd"  "$np" "$mc" "wB97M-V ma-def2-TZVPP TightSCF" "$G" || rc=1
  step "${id}_smdd" "$np" "$mc" "wB97M-V ma-def2-TZVPP TightSCF CPCM(Water)" "$G" smd.blk || rc=1
  exit $rc
fi

# ---------------------------------------------------------------- a main species
# 1. conformers
if [ ! -f "${id}_start.xyz" ]; then
  if [ "$nconf" -gt 1 ]; then
    best=""; beste=""
    : > conformers.txt
    for k in $(seq 1 "$nconf"); do
      [ -f "${id}_c$k.start.xyz" ] || cp "$ROOT/xyz/$id.c$k.xyz" "${id}_c$k.start.xyz"
      if step "${id}_c$k" "$np" "$mc" "r2SCAN-3c Opt TightSCF CPCM(Water)" "* xyzfile $q $m ${id}_c$k.start.xyz" geom.blk && [ -f "${id}_c$k.xyz" ]; then
        e=$(fspe "${id}_c$k.out"); echo "$k $e" >> conformers.txt
        if [ -z "$beste" ] || awk -v a="$e" -v b="$beste" 'BEGIN { exit !(a < b) }'; then beste=$e; best=$k; fi
      else
        echo "$k failed" >> conformers.txt
      fi
    done
    [ -n "$best" ] || { log "${id}  no conformer could be optimized"; exit 1; }
    cp "${id}_c$best.xyz" "${id}_start.xyz"; echo "selected $best" >> conformers.txt
  else
    cp "$ROOT/xyz/$id.c1.xyz" "${id}_start.xyz"
  fi
fi
# 2. geometry and frequencies
optfreq "${id}_start.xyz" || { log "${id}  geometry step failed, species stopped"; exit 1; }
touch GEOM_OK                                   # the derived species may start now
G="* xyzfile $q $m ${id}_optfreq.xyz"
rc=0
# 3. density-functional single points
step "${id}_tz"   "$np" "$mc" "wB97M-V def2-TZVPP TightSCF" "$G" || rc=1
step "${id}_smd"  "$np" "$mc" "wB97M-V def2-TZVPP TightSCF CPCM(Water)" "$G" smd.blk || rc=1
step "${id}_tzd"  "$np" "$mc" "wB97M-V ma-def2-TZVPP TightSCF" "$G" || rc=1
step "${id}_smdd" "$np" "$mc" "wB97M-V ma-def2-TZVPP TightSCF CPCM(Water)" "$G" smd.blk || rc=1
# 4. EPR parameters and spin density of radicals
if [ "$m" -eq 2 ]; then
  eprbas="EPR-II"; : > epr_pre.blk
  case ",$elements," in *,Br,*) eprbas="def2-TZVPP" ;; esac
  if [ "$eprbas" = "EPR-II" ]; then
    extra=""
    for el in P S Cl; do case ",$elements," in *,"$el",*) extra="$extra  NewGTO $el \"IGLO-II\" end"$'\n' ;; esac; done
    [ -n "$extra" ] && printf '%%basis\n%send\n' "$extra" > epr_pre.blk
  fi
  cat >> epr_pre.blk <<EOF
%plots
  dim1 40
  dim2 40
  dim3 40
  Format Gaussian_Cube
  SpinDens("${id}_spindens.cube");
end
EOF
  { echo "%eprnmr"; echo "  gtensor true"
    for el in H C N P F; do case ",$elements," in *,"$el",*) echo "  Nuclei = all $el { aiso, adip }" ;; esac; done
    echo "end"; } > epr_post.blk
  step "${id}_epr" "$np" "$mc" "PBE0 $eprbas TightSCF CPCM(Water)" "$G" epr_pre.blk epr_post.blk || rc=1
fi
[ "$LEVEL" = dft ] && exit $rc

# 5. wavefunction methods
step "${id}_mp2tz" "$np" "$mc" "RI-MP2 def2-TZVPP def2-TZVPP/C RIJCOSX def2/J TightSCF" "$G" || rc=1
step "${id}_mp2qz" "$np" "$mc" "RI-MP2 def2-QZVPP def2-QZVPP/C RIJCOSX def2/J TightSCF" "$G" || rc=1

# Coupled cluster. The open-shell code needs much memory per process, so fewer processes are used than the job has
# cores when the memory per core is small. "need" is the memory per process in MB to start with.
if [ "$m" -gt 1 ]; then
  if   [ "$heavy" -le 4 ];  then need=3000
  elif [ "$heavy" -le 8 ];  then need=6000
  elif [ "$heavy" -le 12 ]; then need=9000
  elif [ "$heavy" -le 16 ]; then need=12000
  else need=16000; fi
else
  if   [ "$heavy" -le 8 ];  then need=2500
  elif [ "$heavy" -le 12 ]; then need=4000
  elif [ "$heavy" -le 16 ]; then need=6000
  else need=9000; fi
fi
fit() { npc=$np; mcc=$((MEM_MB * 3 / 4 / npc)); while [ "$mcc" -lt "$1" ] && [ "$npc" -gt 1 ]; do npc=$((npc - 1)); mcc=$((MEM_MB * 3 / 4 / npc)); done; [ "$mcc" -gt 24000 ] && mcc=24000; }
# cc_run name "keywords" need: with as many processes as the memory allows; after a memory failure with half as many, down to one
cc_run() {
  local name=$1 kw=$2 k=0
  fit "$3"
  while :; do
    run_orca "$name" "$npc" "$mcc" "$kw" "$G" && return 0
    [ "$REFUSED" = 1 ] && return 1
    [ "$npc" -gt 1 ] || return 1
    if memfail "$name"; then npc=$(( (npc + 1) / 2 ))
    elif [ "$heavy" -le 4 ]; then npc=1                    # tiny molecule: more processes than electron pairs
    else return 1; fi
    k=$((k + 1)); mv -f "$name.out" "$name.mem$k.out" 2>/dev/null
    mcc=$((MEM_MB * 3 / 4 / npc)); [ "$mcc" -gt 24000 ] && mcc=24000
    log "$name  once more with $npc process(es) and $mcc MB each"
  done
}
CCKW="DLPNO-CCSD(T) def2-TZVPP def2-TZVPP/C RIJCOSX def2/J TightPNO TightSCF"
if ! cc_run "${id}_cc" "$CCKW" "$need"; then
  # Last resort, recorded as such in the results: the looser NormalPNO thresholds. This is also what happens when the
  # TightPNO calculation does not fit into the wall time of one job.
  [ "$REFUSED" = 1 ] && log "${id}_cc  TightPNO cannot be completed in one job; NormalPNO is computed instead and flagged in the results"
  cc_run "${id}_ccn" "${CCKW/TightPNO/NormalPNO}" "$need" || rc=1
fi
# 6. checks on the smallest species
if [ "$heavy" -le "${VALIDATE_MAX_HEAVY:-3}" ]; then
  cc_run "${id}_can"  "CCSD(T) def2-TZVPP TightSCF" 4000 || rc=1
  cc_run "${id}_ccqz" "${CCKW//def2-TZVPP/def2-QZVPP}" 8000 || rc=1
fi
exit $rc
