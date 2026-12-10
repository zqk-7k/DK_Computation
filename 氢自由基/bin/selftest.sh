#!/bin/bash
# Self-test: nine small species are taken through every kind of step (conformers, geometry, density functional,
# EPR and the pattern of a nitroxide, RI-MP2, DLPNO-CCSD(T), canonical CCSD(T), derived ions), and the results are
# compared with the values obtained by the authors with ORCA 6.1.1.
#   bash bin/selftest.sh start     restrict the package to the nine species and submit one job (40 to 80 minutes)
#   bash bin/status.sh             repeat until it reports "ALL SPECIES FINISHED"
#   bash bin/selftest.sh check     compare; every line must say PASS
#   bash bin/selftest.sh finish    remove the restriction, so that the full run can be submitted
# The nine species stay finished and are not computed again in the full run.
source "$(dirname "${BASH_SOURCE[0]}")/common.sh"
SET="h h2 co hco ch2o ch2oh h2no ch2o__m ch2oh__p"
R="$ROOT/results"

case "$1" in
start)
  [ -n "$ORCA" ] && [ -f "$ORCA" ] || { echo "ORCA not found: fill in config.sh and run bin/check_env.sh first"; exit 1; }
  mkdir -p "$ROOT/work"; echo "$SET" > "$ROOT/work/ONLY"
  HAT_LEVEL=full bash "$ROOT/bin/submit_all.sh" 1      # the self-test always runs at the full level, whatever config.sh says
  echo "Self-test submitted. Watch it with: bash bin/status.sh   Then: bash bin/selftest.sh check"
  ;;
finish)
  rm -f "$ROOT/work/ONLY"
  echo "Restriction removed. The full run can be submitted: bash bin/submit_all.sh <number of jobs>"
  ;;
check)
  [ -f "$ROOT/work/ONLY" ] || echo "note: work/ONLY is not there (the self-test was already finished or never started); checking what exists"
  missing=""
  for id in $SET; do is_finished "$id" || missing="$missing $id"; done
  [ -n "$missing" ] && echo "not finished yet:$missing   (see bash bin/status.sh)"
  bash "$ROOT/bin/analyze.sh" > /dev/null 2>&1
  nfail=0; npass=0
  # val <file> <row id> <column name> [second key column name] [second key]: one cell of a table
  val() { awk -F'\t' -v id="$2" -v col="$3" -v c2="${4:-}" -v k2="${5:-}" 'NR == 1 { for (i = 1; i <= NF; i++) { h = $i; sub(/^#/, "", h); if (h == col) c = i; if (c2 != "" && h == c2) d = i } next }
      $1 == id && (c2 == "" || $d == k2) { print $c; exit }' "$R/$1" 2>/dev/null; }
  # check <what> <value> <expected> <tolerance>
  check() {
    local r
    r=$(awk -v v="$2" -v e="$3" -v t="$4" 'BEGIN { if (v == "" || v == "NA") { print "FAIL (no value)"; exit } d = v - e; if (d < 0) d = -d; printf "%s (difference %.3g, allowed %s)", (d <= t) ? "PASS" : "FAIL", d, t }')
    printf '  %-58s %14s   expected %12s   %s\n' "$1" "${2:-none}" "$3" "$r"
    case "$r" in PASS*) npass=$((npass + 1)) ;; *) nfail=$((nfail + 1)) ;; esac
  }
  echo "ORCA: $(grep -m1 'Program Version' "$ROOT"/work/co/co_optfreq.out 2>/dev/null | sed 's/^ *//')   (reference values: ORCA 6.1.1)"
  echo "Electronic energies (hartree)"
  check "H atom, HF/def2-QZVPP"                     "$(val energies.tsv h HF_QZ)"            -0.499983298  0.000002
  check "H2, DLPNO-CCSD(T)/def2-TZVPP"              "$(val energies.tsv h2 DLPNO_TZ)"        -1.172512278  0.00005
  check "CO, wB97M-V/def2-TZVPP"                    "$(val energies.tsv co wB97MV_TZ)"       -113.338611127 0.0002
  check "CO, DLPNO-CCSD(T)/def2-TZVPP"              "$(val energies.tsv co DLPNO_TZ)"        -113.158299533 0.0005
  check "CH2OH radical, RI-MP2/def2-QZVPP"          "$(val energies.tsv ch2oh MP2_QZ)"       -114.895593912 0.0005
  echo "Bond strengths (kcal/mol) and potentials (V vs RHE)"
  check "1/2 H2 -> H, gas, coupled cluster"         "$(val scale.tsv ref_h2 BDFE_gas)"        48.8  0.3
  check "CO + H -> HCO, water, coupled cluster"     "$(val scale.tsv co BDFE_water)"          17.4  0.3
  check "CO + H -> HCO, potential"                  "$(val scale.tsv co E_V_vs_RHE)"          -1.53 0.02
  check "CO + H -> HCO, water, wB97M-V"             "$(val scale.tsv co BDFE_water_wB97MV)"   17.5  0.3
  check "CH2O + H -> CH2OH, gas, coupled cluster"   "$(val scale.tsv ch2o_O BDFE_gas)"        24.0  0.3
  check "CH2O + H -> CH2OH, water, coupled cluster" "$(val scale.tsv ch2o_O BDFE_water)"      29.3  0.3
  check "CH2O + H -> CH2OH, potential"              "$(val scale.tsv ch2o_O E_V_vs_RHE)"      -1.02 0.02
  check "HCO + H -> CH2O, water, coupled cluster"   "$(val scale.tsv rad_hco BDFE_water)"     88.4  0.3
  check "HCO + H -> CH2O, water, wB97M-V"           "$(val scale.tsv rad_hco BDFE_water_wB97MV)" 86.8 0.3
  echo "Stepwise corners of CH2O + H -> CH2OH"
  check "E(CH2O/CH2O-), V vs SHE"                   "$(val square.tsv ch2o_O 'E(X/X-)_V_vs_SHE')"   -2.03 0.03
  check "pKa(CH2OH radical)"                        "$(val square.tsv ch2o_O 'pKa(XH)')"            14.9  0.5
  check "E(CH2OH+/CH2OH), V vs SHE"                 "$(val square.tsv ch2o_O 'E(XH+/XH)_V_vs_SHE')" -0.11 0.03
  check "pKa(CH2OH+)"                               "$(val square.tsv ch2o_O 'pKa(XH+)')"           -17.7 0.5
  echo "Checks of the method (kcal/mol)"
  check "DLPNO minus canonical CCSD(T), CO + H"     "$(val validation.tsv co DLPNO_minus_canonical)"      0.0 0.5
  check "DLPNO minus canonical CCSD(T), CH2O + H"   "$(val validation.tsv ch2o_O DLPNO_minus_canonical)"  0.2 0.5
  echo "EPR (gauss)"
  check "HCO radical, a(H)"                         "$(val epr_hfc.tsv hco A_iso_gauss element H)"  126.3 3
  check "CH2OH radical, a(13C)"                     "$(val epr_hfc.tsv ch2oh A_iso_gauss element C)" 43.4 2
  check "HCO radical, g(iso)"                       "$(val epr_g.tsv hco g_iso)"                    2.00051 0.0003
  check "H2NO radical, a(N) as computed"            "$(val epr_adducts.tsv h2no a_N_computed)"      6.94 0.7
  check "H2NO radical, a(H) as computed"            "$(val epr_adducts.tsv h2no a_NH_computed)"     15.27 1.5
  check "H2NO radical, lines of the spectrum"       "$(val epr_adducts.tsv h2no lines_H)"           5 0
  check "HDNO radical, lines of the spectrum"       "$(val epr_adducts.tsv h2no lines_D)"           12 0
  echo "Structures"
  for id in h2 co hco ch2o ch2oh h2no ch2o__m ch2oh__p; do
    im=$(val thermo.tsv "$id" imaginary); bo=$(val thermo.tsv "$id" bonds_after_optimization)
    if [ "$im" = 0 ] && [ "$bo" = same ]; then r=PASS; npass=$((npass + 1)); else r=FAIL; nfail=$((nfail + 1)); fi
    printf '  %-58s %14s   expected %12s   %s\n' "$id: imaginary frequencies / bonds" "${im:-none} / ${bo:-none}" "0 / same" "$r"
  done
  cf=$(val conformers.tsv ch2oh kept kept yes)
  if [ "$cf" = yes ]; then r=PASS; npass=$((npass + 1)); else r=FAIL; nfail=$((nfail + 1)); fi
  printf '  %-58s %14s   expected %12s   %s\n' "CH2OH radical: a conformer was selected" "${cf:-none}" "yes" "$r"
  echo
  if [ "$nfail" -eq 0 ]; then echo "SELF-TEST PASSED ($npass checks). Next: bash bin/selftest.sh finish"
  else echo "SELF-TEST: $nfail of $((npass + nfail)) checks FAILED. See AGENTS.md, step 3."; exit 1; fi
  ;;
*)
  echo "usage: bash bin/selftest.sh start | check | finish"; exit 2 ;;
esac
