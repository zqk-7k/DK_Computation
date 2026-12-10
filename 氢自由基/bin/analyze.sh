#!/bin/bash
# Turns the collected energies into the acceptor scale. Can be run at any time; unfinished entries show NA.
#   bash bin/analyze.sh
# Writes into results/:
#   scale.tsv, scale_sorted.tsv   one line per reaction X + H -> products (sorted: easiest acceptor first)
#   square.tsv                    stepwise corners of every addition: E(X/X-), pKa(XH), E(XH+/XH), pKa(XH+), their sum
#                                 and the value of the scale next to it
#   validation.tsv                small species: DLPNO against canonical CCSD(T), and the basis-set correction
#   summary.txt                   how many reactions are complete and how far the method is from measured values
# Quantities (kcal/mol unless noted):
#   BDE_gas      enthalpy released when X takes up a hydrogen atom, gas phase, 298 K
#   BDFE_gas     the same as a free energy (1 atm)
#   BDFE_water   the same in water (1 M); for bond-breaking reactions the free energy released by the reaction
#   E            standard potential of X + H+ + e- -> products, V vs RHE:  E = (BDFE_water - 52.8) / 23.06
# Main columns: DLPNO-CCSD(T)/def2-TZVPP with an MP2 basis-set correction. Columns marked wB97MV: density functional only.
source "$(dirname "${BASH_SOURCE[0]}")/common.sh"
bash "$ROOT/bin/collect.sh" > /dev/null
R="$ROOT/results"
awk -F'\t' -v OFS='\t' -v R="$R" '
function ok(x) { return (x != "" && x != "NA") }
function ecc(s) { return ok(cc[s]) ? cc[s] : ccn[s] }
function ecomp(s,   st, sq, cbs, e) {           # composite electronic energy, hartree
  if (nat[s] == 1) { if (!ok(hft[s]) || !ok(hfq[s])) return "NA"; return hfq[s] + (hfq[s] - hft[s]) / A }
  e = ecc(s)
  if (!ok(e) || !ok(m2t[s]) || !ok(m2q[s]) || !ok(m2tc[s]) || !ok(m2qc[s])) return "NA"
  st = m2t[s] - m2tc[s]; sq = m2q[s] - m2qc[s]
  cbs = sq + (sq - st) / A + (P4 * m2qc[s] - P3 * m2tc[s]) / (P4 - P3)
  return e + (cbs - m2t[s])
}
function el(s, lev) { return (lev == "cc") ? ecomp(s) : tz[s] }
function ggas(s, lev,   e) {                    # free energy, gas, 1 atm
  e = el(s, lev); if (!ok(e)) return "NA"
  if (nat[s] == 1) return e * EH + GH
  if (!ok(gc[s])) return "NA"
  return (e + gc[s]) * EH
}
function hgas(s, lev,   e) {                    # enthalpy, gas
  e = el(s, lev); if (!ok(e)) return "NA"
  if (nat[s] == 1) return e * EH + 1.481
  if (!ok(hc[s])) return "NA"
  return (e + hc[s]) * EH
}
function gaq(s, lev,   g) {                     # free energy in water, 1 M
  g = ggas(s, lev); if (!ok(g)) return "NA"
  if (s == "h") return g + HAQ                  # hydrogen atom: 52.8 - 48.6 (Agarwal 2022)
  if (s in XFER) return g + XFER[s]             # measured transfer free energies, see BEGIN
  if (!ok(smd[s]) || !ok(tz[s])) return "NA"
  return g + (smd[s] - tz[s]) * EH + SS
}
function gd(s) {                                # free energy in water at the diffuse-basis density-functional level
  if (!ok(tzd[s]) || !ok(smdd[s]) || !ok(gc[s])) return "NA"
  return (smdd[s] + gc[s]) * EH + SS
}
function changed(s) { return (cn[s] != "" && cn[s] != "same" && cn[s] != "NA") }
function fmt(x, d) { return ok(x) ? sprintf("%." d "f", x) : "NA" }
function dev(x, r, d) { return (ok(x) && r != "") ? sprintf("%." d "f", x - r) : "" }
function stat(key, d) { if (d != "") { d += 0; ns[key]++; sa[key] += (d < 0 ? -d : d); if ((d < 0 ? -d : d) > mx[key]) mx[key] = (d < 0 ? -d : d) } }
function sumline(key, text, unit) { if (ns[key] > 0) printf "  %-58s n = %3d   mean |error| %.2f   largest %.2f %s\n", text, ns[key], sa[key] / ns[key], mx[key], unit > (R "/summary.txt") }
BEGIN { EH = 627.5095; GH = 1.481 - 8.175; HAQ = 4.24; SS = 1.89; C = 52.8; F = 23.06; LN10 = 1.3643
        GHP = -6.28 - 265.9 + 1.89                # proton in water, 1 M (Kelly, Cramer, Truhlar 2006)
        ESHE = 4.28                               # absolute potential of the standard hydrogen electrode, V, same source
        XFER["h2o"] = -2.05                       # liquid water from the gas at 1 atm
        XFER["hcl"] = -8.58; XFER["hbr"] = -12.09 # H+(aq) + X-(aq) at pH 0 from the gas
        XFER["hf"] = -5.64                        # undissociated HF(aq)
        A = exp(7.88 * (2 - sqrt(3))) - 1; P4 = exp(2.97 * log(4)); P3 = exp(2.97 * log(3))
        print "#id", "category", "label", "kind", "BDE_gas", "BDFE_gas", "BDFE_water", "E_V_vs_RHE", "BDFE_water_wB97MV", "E_wB97MV", "ref_E", "E_minus_ref", "ref_BDFE_gas", "gas_minus_ref", "flags", "note" > (R "/scale.tsv")
        print "#id", "label", "E(X/X-)_V_vs_SHE", "ref", "pKa(XH)", "ref", "E(XH+/XH)_V_vs_SHE", "ref", "pKa(XH+)", "ref", "E_sum_of_corners_V", "E_scale_V_vs_RHE", "sum_minus_scale", "flags" > (R "/square.tsv")
        print "#id", "label", "DLPNO_minus_canonical", "MP2_increment_TZ_to_QZ", "DLPNO_increment_TZ_to_QZ" > (R "/validation.tsv") }
FNR == 1 { nf++ }
/^#/ { next }
nf == 1 { q[$1] = $2; nat[$1] = $4; next }
nf == 2 { tz[$1] = $2; smd[$1] = $3; tzd[$1] = $4; smdd[$1] = $5; m2t[$1] = $6; m2tc[$1] = $7; m2q[$1] = $8; m2qc[$1] = $9; cc[$1] = $10; ccn[$1] = $11; can[$1] = $12; ccq[$1] = $13; hft[$1] = $14; hfq[$1] = $15; next }
nf == 3 { hc[$1] = $4; gc[$1] = $6; ni[$1] = $7; cn[$1] = $14; next }
nf == 4 {
  n = split($4, pr, ","); flags = ""; all = $3; for (i = 1; i <= n; i++) all = all "," pr[i]
  m = split(all, sp, ","); ion = 0
  for (i = 1; i <= m; i++) { s = sp[i]; if (q[s] != 0) ion = 1; if (ok(ni[s]) && ni[s] > 0) flags = flags "imag:" s " "; if (!ok(cc[s]) && ok(ccn[s])) flags = flags "NormalPNO:" s " "; if (changed(s)) flags = flags "bonds_changed:" s " " }
  if (ion) flags = "ion " flags
  nrx++
  if ($5 == "half_h2") {
    for (L = 1; L <= 2; L++) { lev = (L == 1) ? "cc" : "dft"; a = ggas($3, lev); b = ggas(pr[1], lev); v[L] = (ok(a) && ok(b)) ? (2 * a - b) / 2 : "NA" }
    d = dev(v[1], $8, 1); stat("gas", d)
    print $1, $2, $13, "check", "", fmt(v[1], 1), "", "", fmt(v[2], 1), "", "", "", $8, d, flags, $14 > (R "/scale.tsv")
    next
  }
  hp = ($5 == "hplus") ? GHP : 0
  for (L = 1; L <= 2; L++) {
    lev = (L == 1) ? "cc" : "dft"
    sg = 0; sa_ = 0; sh = 0; okg = 1; oka = 1; okh = 1
    for (i = 1; i <= n; i++) { x = ggas(pr[i], lev); y = gaq(pr[i], lev); z = hgas(pr[i], lev); if (ok(x)) sg += x; else okg = 0; if (ok(y)) sa_ += y; else oka = 0; if (ok(z)) sh += z; else okh = 0 }
    x = ggas($3, lev); y = gaq($3, lev); z = hgas($3, lev)
    bg[L] = (okg && ok(x) && ok(ggas("h", lev)) && $5 != "hplus") ? -(sg - x - ggas("h", lev)) : "NA"
    bh[L] = (okh && ok(z) && ok(hgas("h", lev)) && $5 != "hplus") ? -(sh - z - hgas("h", lev)) : "NA"
    ba[L] = (oka && ok(y) && ok(gaq("h", lev))) ? -(sa_ - y - gaq("h", lev) - hp) : "NA"
    e[L] = ok(ba[L]) ? (ba[L] - C) / F : "NA"
  }
  if (ok(e[1])) ncc++; if (ok(e[2])) ndft++
  d1 = dev(e[1], $7, 2); d2 = dev(bg[1], $8, 1)
  stat(ion ? "E_ion" : "E", d1); stat("gas", d2); stat(ion ? "Edft_ion" : "Edft", dev(e[2], $7, 2))
  print $1, $2, $13, $5, fmt(bh[1], 1), fmt(bg[1], 1), fmt(ba[1], 1), fmt(e[1], 2), fmt(ba[2], 1), fmt(e[2], 2), $7, d1, $8, d2, flags, $14 > (R "/scale.tsv")

  # checks on small species: local approximation and basis-set correction, electronic energies only
  okv = ok(can[$3]) && ok(cc[$3]) && ok(ccq[$3]) && ok(m2t[$3]) && ok(m2q[$3]) && ok(hft["h"]) && ok(hfq["h"]) && $5 != "hplus"
  sc = 0; sn_ = 0; sq_ = 0; smt = 0; smq = 0
  for (i = 1; i <= n; i++) { s = pr[i]; if (!(ok(can[s]) && ok(cc[s]) && ok(ccq[s]) && ok(m2t[s]) && ok(m2q[s]))) okv = 0; else { sc += cc[s]; sn_ += can[s]; sq_ += ccq[s]; smt += m2t[s]; smq += m2q[s] } }
  if (okv) {
    dcc = -(sc - cc[$3] - hft["h"]) * EH; dcan = -(sn_ - can[$3] - hft["h"]) * EH; dq = -(sq_ - ccq[$3] - hfq["h"]) * EH
    dmt = -(smt - m2t[$3] - hft["h"]) * EH; dmq = -(smq - m2q[$3] - hfq["h"]) * EH
    stat("dlpno", dcc - dcan); stat("inc", (dmq - dmt) - (dq - dcc))
    print $1, $13, fmt(dcc - dcan, 2), fmt(dmq - dmt, 2), fmt(dq - dcc, 2) > (R "/validation.tsv")
  }

  # the corners of the square scheme
  if ($6 != "") {
    split($6, dsp, ","); am = dsp[1]; pp = dsp[2]; p1 = pr[1]
    ga = gd($3); gp = gd(p1); gam = gd(am); gpp = gd(pp)
    ea = (ok(ga) && ok(gam)) ? -(gam - ga) / F - ESHE : "NA"
    pkp = (ok(gam) && ok(gp)) ? (gam + GHP - gp) / LN10 : "NA"
    ep = (ok(gp) && ok(gpp)) ? -(gp - gpp) / F - ESHE : "NA"
    pkpp = (ok(ga) && ok(gpp)) ? (ga + GHP - gpp) / LN10 : "NA"
    # Both paths around the square end at the same sum, E(X/X-) + 0.0592 pKa(XH) = E(XH+/XH) + 0.0592 pKa(XH+).
    # It is compared with the value of the scale (coupled cluster if available): see METHODS.md, "Stepwise corners".
    ec = (ok(ga) && ok(gp)) ? (ga + GHP - ESHE * F - gp) / F : "NA"
    es = ok(e[1]) ? e[1] : e[2]
    sf = ""; if (ok(ea) && ea < -2.6) sf = sf "anion probably not bound "; if (ok(ni[am]) && ni[am] > 0) sf = sf "imag:" am " "; if (ok(ni[pp]) && ni[pp] > 0) sf = sf "imag:" pp " "
    if (changed(am)) sf = sf "bonds_changed:" am " [" cn[am] "] "; if (changed(pp)) sf = sf "bonds_changed:" pp " [" cn[pp] "] "
    stat("EA", dev(ea, $9, 2)); stat("pK", dev(pkp, $10, 1)); stat("EA", dev(ep, $11, 2)); stat("pK", dev(pkpp, $12, 1))
    if (ok(ec) && ok(es)) { ncl++; scl += ec - es }
    print $1, $13, fmt(ea, 2), $9, fmt(pkp, 1), $10, fmt(ep, 2), $11, fmt(pkpp, 1), $12, fmt(ec, 2), fmt(es, 2), (ok(ec) && ok(es)) ? sprintf("%.2f", ec - es) : "NA", sf > (R "/square.tsv")
  }
}
END {
  printf "reactions: %d   with the coupled-cluster value: %d   with the wB97M-V value: %d\n", nrx, ncc, ndft > (R "/summary.txt")
  print "Deviation from measured values (potentials in V, energies in kcal/mol):" > (R "/summary.txt")
  sumline("E", "E, coupled cluster, neutral species", "V"); sumline("E_ion", "E, coupled cluster, reactions with ions", "V")
  sumline("Edft", "E, wB97M-V, neutral species", "V"); sumline("Edft_ion", "E, wB97M-V, reactions with ions", "V")
  sumline("gas", "gas-phase BDFE, coupled cluster", "kcal/mol")
  sumline("EA", "one-electron potentials of the square scheme, wB97M-V", "V"); sumline("pK", "pKa values of the square scheme, wB97M-V", "pK units")
  if (ncl > 0) printf "  %-58s n = %3d   mean %.2f V (expected: about -0.15, see METHODS.md)\n", "sum of the corners minus the scale value", ncl, scl / ncl > (R "/summary.txt")
  print "Internal checks on the smallest species (kcal/mol):" > (R "/summary.txt")
  sumline("dlpno", "DLPNO-CCSD(T) minus canonical CCSD(T), def2-TZVPP", "kcal/mol"); sumline("inc", "basis-set increment: MP2 minus DLPNO-CCSD(T)", "kcal/mol")
}' "$ROOT/species.tsv" "$R/energies.tsv" "$R/thermo.tsv" "$ROOT/reactions.tsv"

{ head -n 1 "$R/scale.tsv"
  tail -n +2 "$R/scale.tsv" | awk -F'\t' -v OFS='\t' '{ k = ($8 != "" && $8 != "NA") ? $8 : (($10 != "" && $10 != "NA") ? $10 : -99); print k, $0 }' | sort -t"$TAB" -k1,1gr | cut -f2-
} > "$R/scale_sorted.tsv"
cat "$R/summary.txt"
bash "$ROOT/bin/epr_spectra.sh"
echo "written: scale.tsv, scale_sorted.tsv, square.tsv, validation.tsv, summary.txt, epr_adducts.tsv, epr_spectra/ in $R"
