#!/bin/bash
# Reads everything that is needed later out of the ORCA outputs and puts it into results/.
#   bash bin/collect.sh          tables, optimized geometries, Hessians, versions
#   bash bin/collect.sh full     the same, plus results/raw_outputs.tar.gz (all inputs and outputs) and
#                                results/spin_density_cubes.tar.gz
# Tables (tab-separated; energies in hartree; NA = not available):
#   energies.tsv     electronic energies at every level
#   thermo.tsv       zero-point energy, enthalpy and free-energy corrections, lowest frequencies, symmetry, and whether
#                    the optimized structure still has the bonds of the structure it was started from
#   diagnostics.tsv  T1 diagnostics, <S**2>, size of the triples correction
#   epr_g.tsv, epr_hfc.tsv, spin.tsv   g values, isotropic hyperfine couplings, Loewdin spin populations of radicals
#   conformers.tsv   energies of the conformers that were optimized and which one was kept
source "$(dirname "${BASH_SOURCE[0]}")/common.sh"
R="$ROOT/results"; mkdir -p "$R/xyz_opt" "$R/hess"
fspe() { is_done "$1" && grep "FINAL SINGLE POINT ENERGY" "$1" | tail -n 1 | awk '{print $NF}'; }
mp2c() { is_done "$1" && grep "MP2 CORRELATION ENERGY" "$1" | tail -n 1 | grep -oE -- '-[0-9]+\.[0-9]+' | head -n 1; }
dots() { is_done "$2" && grep -F "$1" "$2" | tail -n 1 | awk '{for (i = 1; i <= NF; i++) if ($i == "...") {print $(i + 1); exit}}'; }
s2()   { is_done "$1" && grep -F 'Expectation value of <S**2>' "$1" | tail -n 1 | awk '{print $NF}'; }
na()   { if [ -n "$1" ]; then printf '\t%s' "$1"; else printf '\tNA'; fi; }
# conn <reference xyz> <optimized xyz>: "same", or the bonds that were lost or formed during the optimization
# (atoms numbered from 0 as in the ORCA output). Two atoms count as bonded below 1.3 times the sum of their covalent radii.
conn() {
  [ -f "$1" ] && [ -f "$2" ] || { echo NA; return; }
  awk 'BEGIN { r["H"] = 0.31; r["C"] = 0.76; r["N"] = 0.71; r["O"] = 0.66; r["F"] = 0.57; r["P"] = 1.07; r["S"] = 1.05; r["Cl"] = 1.02; r["Br"] = 1.20 }
    FNR == 1 { f++; n[f] = $1 + 0 }
    FNR > 2 && FNR <= n[f] + 2 { k = FNR - 3; el[f, k] = $1; x[f, k] = $2; y[f, k] = $3; z[f, k] = $4 }
    END {
      if (n[1] != n[2]) { print "NA"; exit }
      out = ""
      for (i = 0; i < n[1]; i++) for (j = i + 1; j < n[1]; j++) {
        lim = 1.3 * (r[el[1, i]] + r[el[1, j]])
        d1 = sqrt((x[1, i] - x[1, j]) ^ 2 + (y[1, i] - y[1, j]) ^ 2 + (z[1, i] - z[1, j]) ^ 2)
        d2 = sqrt((x[2, i] - x[2, j]) ^ 2 + (y[2, i] - y[2, j]) ^ 2 + (z[2, i] - z[2, j]) ^ 2)
        if (d1 < lim && d2 >= 1.1 * lim) out = out sprintf("%slost %s%d-%s%d (%.2f A)", out == "" ? "" : "; ", el[1, i], i, el[1, j], j, d2)
        if (d1 >= lim && d2 < 0.95 * lim) out = out sprintf("%snew %s%d-%s%d (%.2f A)", out == "" ? "" : "; ", el[1, i], i, el[1, j], j, d2)
      }
      print (out == "") ? "same" : out }' "$1" "$2"
}

printf '#id\twB97MV_TZ\twB97MV_TZ_SMD\twB97MV_maTZ\twB97MV_maTZ_SMD\tMP2_TZ\tMP2_TZ_corr\tMP2_QZ\tMP2_QZ_corr\tDLPNO_TZ\tDLPNO_TZ_NormalPNO\tCCSDT_TZ_canonical\tDLPNO_QZ\tHF_TZ\tHF_QZ\n' > "$R/energies.tsv"
printf '#id\tE_r2SCAN3c\tZPE\tH_minus_Eel\tTS\tG_minus_Eel\timaginary\tfreq1\tfreq2\tfreq3\tpoint_group\tsymmetry_number\tS2_r2SCAN3c\tbonds_after_optimization\n' > "$R/thermo.tsv"
printf '#id\tT1_DLPNO\tS2_UHF\ttriples_DLPNO\tT1_canonical\tPNO_setting\n' > "$R/diagnostics.tsv"
printf '#id\tg1\tg2\tg3\tg_iso\tS2_PBE0\n' > "$R/epr_g.tsv"
printf '#id\tatom\telement\tA_iso_MHz\tA_iso_gauss\n' > "$R/epr_hfc.tsv"
printf '#id\tatom\telement\tspin_population\n' > "$R/spin.tsv"
printf '#id\tconformer\tE_r2SCAN3c\tkept\n' > "$R/conformers.tsv"
n=0; ver=""
while IFS="$TAB" read -r id cls base; do
  d="$ROOT/work/$id"; [ -d "$d" ] || continue
  n=$((n + 1))
  { printf '%s' "$id"
    for f in tz smd tzd smdd; do na "$(fspe "$d/${id}_$f.out")"; done
    na "$(fspe "$d/${id}_mp2tz.out")"; na "$(mp2c "$d/${id}_mp2tz.out")"; na "$(fspe "$d/${id}_mp2qz.out")"; na "$(mp2c "$d/${id}_mp2qz.out")"
    for f in cc ccn can ccqz hftz hfqz; do na "$(fspe "$d/${id}_$f.out")"; done
    printf '\n'; } >> "$R/energies.tsv"
  o="$d/${id}_optfreq.out"
  if is_done "$o"; then
    [ -z "$ver" ] && ver=$(grep -m1 "Program Version" "$o" | sed 's/^ *//')
    eel=$(dots "Electronic energy" "$o"); htot=$(dots "Total Enthalpy" "$o")
    hc=""; [ -n "$eel" ] && [ -n "$htot" ] && hc=$(awk -v h="$htot" -v e="$eel" 'BEGIN { printf "%.8f", h - e }')
    fr=$(awk '/VIBRATIONAL FREQUENCIES/ { k = 0; delete v } /cm\*\*-1/ && $2 + 0 != 0 { if (k < 3) v[k++] = $2 } END { printf "%s\t%s\t%s", (0 in v) ? v[0] : "NA", (1 in v) ? v[1] : "NA", (2 in v) ? v[2] : "NA" }' "$o")
    pg=$(grep "Point Group:" "$o" | tail -n 1 | sed -E 's/.*Point Group: *([^,]+),.*/\1/'); sn=$(grep "Symmetry Number:" "$o" | tail -n 1 | awk '{print $NF}')
    { printf '%s' "$id"; na "$eel"; na "$(dots "Zero point energy" "$o")"; na "$hc"; na "$(dots "Final entropy term" "$o")"; na "$(dots "G-E(el)" "$o")"
      if [ "$cls" = derived ]; then refxyz="$ROOT/work/$base/${base}_optfreq.xyz"; else refxyz="$ROOT/xyz/$id.c1.xyz"; fi
      printf '\t%s\t%s' "$(grep -c "imaginary mode" "$o")" "$fr"; na "$pg"; na "$sn"; na "$(s2 "$o")"; printf '\t%s\n' "$(conn "$refxyz" "$d/${id}_optfreq.xyz")"; } >> "$R/thermo.tsv"
    cp "$d/${id}_optfreq.xyz" "$R/xyz_opt/$id.xyz" 2>/dev/null
    cp "$d/${id}_optfreq.hess" "$R/hess/$id.hess" 2>/dev/null
  fi
  c="$d/${id}_cc.out"; pno=TightPNO
  if ! is_done "$c" && is_done "$d/${id}_ccn.out"; then c="$d/${id}_ccn.out"; pno=NormalPNO; fi
  if is_done "$c"; then
    { printf '%s' "$id"; na "$(dots "T1 diagnostic" "$c")"; na "$(s2 "$c")"; na "$(dots "Triples Correction (T)" "$c")"; na "$(dots "T1 diagnostic" "$d/${id}_can.out")"; printf '\t%s\n' "$pno"; } >> "$R/diagnostics.tsv"
  fi
  e="$d/${id}_epr.out"
  if is_done "$e"; then
    g=$(grep "g(tot)" "$e" | tail -n 1 | awk '{print $2 "\t" $3 "\t" $4 "\t" $NF}'); giso=$(echo "$g" | cut -f4)
    { printf '%s\t%s' "$id" "${g:-NA	NA	NA	NA}"; na "$(s2 "$e")"; printf '\n'; } >> "$R/epr_g.tsv"
    awk -v id="$id" -v g="${giso:-2.0023}" '/^ *Nucleus +[0-9]+[A-Za-z]+ *:/ { s = $2; a = s; sub(/[A-Za-z]+$/, "", a); el = s; sub(/^[0-9]+/, "", el) }
      /A\(iso\)=/ { v = $NF; printf "%s\t%s\t%s\t%.4f\t%.4f\n", id, a, el, v, v / (1.3996245 * g) }' "$e" >> "$R/epr_hfc.tsv"
    awk -v id="$id" '/LOEWDIN ATOMIC CHARGES AND SPIN POPULATIONS/ { p = 1; next } p && /^ *[0-9]+ +[A-Za-z]+ *:/ { s = $NF + 0; if (s >= 0.03 || s <= -0.03) printf "%s\t%s\t%s\t%.4f\n", id, $1, $2, s }
      p && /Sum of atomic/ { exit }' "$e" >> "$R/spin.tsv"
  fi
  if [ -f "$d/conformers.txt" ]; then
    sel=$(awk '$1 == "selected" {print $2}' "$d/conformers.txt")
    awk -v id="$id" -v sel="$sel" '$1 != "selected" { printf "%s\t%s\t%s\t%s\n", id, $1, $2, ($1 == sel) ? "yes" : "no" }' "$d/conformers.txt" >> "$R/conformers.tsv"
  fi
done < <(awk -F'\t' '$1 !~ /^#/ {print $1 "\t" $7 "\t" $8}' "$ROOT/species.tsv")

{ echo "collected: $(date '+%F %T')"; echo "host: $(hostname)"; echo "ORCA: $ORCA"; echo "${ver:-ORCA version: not found}"
  command -v mpirun >/dev/null 2>&1 && echo "MPI: $(mpirun --version 2>&1 | head -n 1)"
  echo "settings: NPROCS=$NPROCS MEM_GB=$MEM_GB LEVEL=$LEVEL MAX_HEAVY=$MAX_HEAVY VALIDATE_MAX_HEAVY=${VALIDATE_MAX_HEAVY:-3}"
  echo "species with data: $n"
  # processes times run time of every step in work/progress.log; the scheduler bills the cores of the whole job, which is more
  [ -f "$ROOT/work/progress.log" ] && awk '/ ok=/ { t = 0; p = 1; for (i = 2; i <= NF; i++) { if ($i == "s") t = $(i - 1); if ($i == "(np") { p = $(i + 1); sub(",", "", p) } } s += t * p; k++ }
    END { printf "ORCA steps run: %d   core-hours used by them (processes x time): %.0f\n", k, s / 3600 }' "$ROOT/work/progress.log"; } > "$R/versions.txt"
cp "$ROOT/species.tsv" "$ROOT/reactions.tsv" "$ROOT/epr_groups.tsv" "$ROOT/epr_reference.tsv" "$R/" 2>/dev/null
echo "data of $n species written to $R"

if [ "$1" = full ]; then
  ( cd "$ROOT" && find work -type f \( -name '*.inp' -o -name '*.out' -o -name '*_optfreq.xyz' -o -name '*_trj.xyz' -o -name '*.hess' -o -name 'conformers.txt' -o -name 'progress.log' -o -name 'FAILED' -o -name '*.killed' \) -print0 | tar -czf "$R/raw_outputs.tar.gz" --null -T - )
  ( cd "$ROOT" && find work -type f -name '*_spindens.cube' -print0 | tar -czf "$R/spin_density_cubes.tar.gz" --null -T - )
  ls -la "$R"/*.tar.gz | awk '{print $5 " bytes  " $NF}'
fi
