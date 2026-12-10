#!/bin/bash
# EPR patterns of the radicals with the unpaired electron on an N-O group (spin adducts such as DMPO-H, nitroxides)
# and of their deuterium analogues (DMPO-D), from the computed isotropic hyperfine couplings.
# Run by analyze.sh; can also be run alone:
#   bash bin/epr_spectra.sh [line width in gauss, default 0.7]
# Reads epr_groups.tsv (which nuclei belong to the pattern), epr_reference.tsv (measured couplings) and
# results/epr_hfc.tsv, and writes
#   results/epr_adducts.tsv           computed couplings, the couplings used for the spectra and where they come from
#   results/epr_spectra/<id>_H.*      the radical as it is: sticks (.sticks.tsv), first-derivative curve (.curve.tsv), picture (.svg)
#   results/epr_spectra/<id>_D.*      the same with the added hydrogen replaced by deuterium (one beta hydrogen, or the
#                                     N-H hydrogen); only for the type "nitroxide", where that is the hydrogen that was added
#   results/epr_spectra/<id>_H_calc.* for radicals with measured couplings: the pattern from the unmodified computed values
# How the pattern is built:
#   - the beta hydrogens of a nitroxide exchange positions quickly in solution, so their couplings are averaged;
#   - a(N) of dialkyl nitroxides (type "nitroxide" in epr_groups.tsv) is computed too small at a fixed geometry in a
#     continuum solvent: the out-of-plane motion of the nitrogen and the hydrogen bonds from water are missing.
#     Where a measured value exists it is used; otherwise the computed a(N) is multiplied by one factor fitted to the
#     measured nitroxides of epr_reference.tsv. Radicals of the type "other" are left as computed;
#   - a deuteron at the same position has a(D) = 0.153506 a(H) (ratio of the nuclear g factors) and spin 1;
#   - first-order pattern (lines at sums of m_I a), Lorentzian first-derivative line shape;
#   - couplings of more distant hydrogens are not resolved in such spectra and are left out.
source "$(dirname "${BASH_SOURCE[0]}")/common.sh"
R="$ROOT/results"; S="$R/epr_spectra"; LW=${1:-0.7}
[ -f "$R/epr_hfc.tsv" ] && [ -f "$ROOT/epr_groups.tsv" ] || { echo "no EPR data yet"; exit 0; }
mkdir -p "$S"
awk -F'\t' -v OFS='\t' -v S="$S" -v R="$R" -v LW="$LW" '
function abs(x) { return x < 0 ? -x : x }
function mean(list, id,   k, n, a, s, c) { n = split(list, a, ","); s = 0; c = 0; for (k = 1; k <= n; k++) if ((id, a[k]) in A) { s += abs(A[id, a[k]]); c++ } return c ? s / c : "" }
function smean(list, id,   k, n, a, s, c) { n = split(list, a, ","); s = 0; c = 0; for (k = 1; k <= n; k++) if ((id, a[k]) in A) { s += A[id, a[k]]; c++ } return c ? abs(s / c) : "" }
function count(list,   a) { return (list == "-" || list == "") ? 0 : split(list, a, ",") }
function reset() { delete pos; delete wt; np = 1; pos[1] = 0; wt[1] = 1; span = 0 }
function addnuc(I, a, times,   t, k, m, key, tmp) {      # couple "times" equivalent nuclei of spin I
  for (t = 1; t <= times; t++) {
    delete tmp
    for (k = 1; k <= np; k++) for (m = -I; m <= I + 1e-9; m += 1) { key = sprintf("%.3f", pos[k] + m * a); tmp[key] += wt[k] / (2 * I + 1) }
    delete pos; delete wt; np = 0
    for (key in tmp) { np++; pos[np] = key + 0; wt[np] = tmp[key] }
    span += I * a
  }
}
function pattern(aN, nN, nb, ab, nn, an, ap, deut) {      # deut = 1: one hydrogen replaced by deuterium
  reset(); addnuc(1, aN, nN)
  if (!deut) { if (nb && ab != "") addnuc(0.5, ab, nb); if (nn && an != "") addnuc(0.5, an, nn) }
  else if (nb && ab != "") { if (nb > 1) addnuc(0.5, ab, nb - 1); addnuc(1, GD * ab, 1); if (nn && an != "") addnuc(0.5, an, nn) }
  else { if (nn > 1) addnuc(0.5, an, nn - 1); addnuc(1, GD * an, 1) }
  if (ap != "") addnuc(0.5, ap, 1)
}
function title(id, what, aN, nN, nb, ab, nn, an, ap, deut,   t) {
  t = sprintf("%s%s (%s): a(N) = %.2f G%s", id, deut ? " with one D" : "", what, aN, nN > 1 ? sprintf(" (%d N)", nN) : "")
  if (nb && ab != "" && nb - (deut ? 1 : 0) > 0) t = t sprintf(", a(H-beta) = %.2f G (%d H)", ab, nb - (deut ? 1 : 0))
  if (nn && an != "" && nn - ((deut && !nb) ? 1 : 0) > 0) t = t sprintf(", a(NH) = %.2f G (%d H)", an, nn - ((deut && !nb) ? 1 : 0))
  if (deut) t = t sprintf(", a(D) = %.2f G", GD * ((nb && ab != "") ? ab : an))
  if (ap != "") t = t sprintf(", a(P) = %.2f G", ap)
  return t
}
function write(name, ttl,   k, b, s, d, mx, i, npt, x0, x1, pts, W, H, X, t, f) {
  f = S "/" name ".sticks.tsv"; print "#offset_gauss", "relative_intensity" > f
  for (k = 1; k <= np; k++) print sprintf("%.3f", pos[k]), sprintf("%.5f", wt[k]) > f
  close(f)
  x1 = span + 12; x0 = -x1; npt = 0; mx = 0
  for (b = x0; b <= x1 + 1e-9; b += 0.05) { s = 0; for (k = 1; k <= np; k++) { d = b - pos[k]; s += wt[k] * (-2 * d * LW * LW) / ((d * d + LW * LW) ^ 2) } npt++; bx[npt] = b; by[npt] = s; if (abs(s) > mx) mx = abs(s) }
  f = S "/" name ".curve.tsv"; print "#offset_gauss", "first_derivative" > f
  for (i = 1; i <= npt; i++) print sprintf("%.2f", bx[i]), sprintf("%.5f", mx ? by[i] / mx : 0) > f
  close(f)
  W = 760; H = 280; f = S "/" name ".svg"; pts = ""
  for (i = 1; i <= npt; i++) pts = pts sprintf("%.1f,%.1f ", 40 + (bx[i] - x0) / (x1 - x0) * (W - 80), 130 - (mx ? by[i] / mx : 0) * 95)
  print "<svg xmlns=\"http://www.w3.org/2000/svg\" viewBox=\"0 0 " W " " H "\" font-family=\"Arial, sans-serif\">" > f
  print "<rect width=\"" W "\" height=\"" H "\" fill=\"#ffffff\"/><text x=\"40\" y=\"22\" font-size=\"14\">" ttl "</text>" > f
  print "<line x1=\"40\" y1=\"240\" x2=\"" W - 40 "\" y2=\"240\" stroke=\"#888\"/>" > f
  for (t = int(x0 / 10) * 10; t <= x1; t += 10) { X = 40 + (t - x0) / (x1 - x0) * (W - 80); print "<line x1=\"" X "\" y1=\"240\" x2=\"" X "\" y2=\"245\" stroke=\"#888\"/><text x=\"" X "\" y=\"260\" font-size=\"12\" text-anchor=\"middle\" fill=\"#555\">" t "</text>" > f }
  print "<text x=\"" W / 2 "\" y=\"276\" font-size=\"12\" text-anchor=\"middle\" fill=\"#555\">field offset / G</text>" > f
  print "<polyline points=\"" pts "\" fill=\"none\" stroke=\"#1f5fb4\" stroke-width=\"1.4\"/></svg>" > f
  close(f)
}
BEGIN { GD = 0.153506 }
FNR == 1 { nf++ }
/^#/ { next }
nf == 1 { refN[$1] = $2; refH[$1] = $3; infit[$1] = ($6 == "no") ? 0 : 1; next }      # measured couplings
nf == 2 { A[$1, $2] = $5; next }                            # computed couplings, gauss
nf == 3 {
  id = $1; split($2, na, ","); if (!((id, na[1]) in A)) next
  n++; ids[n] = id; nN[id] = count($2); cN[id] = mean($2, id); nB[id] = count($3); cB[id] = nB[id] ? smean($3, id) : ""; nH[id] = count($4); cH[id] = nH[id] ? smean($4, id) : ""
  cP[id] = ""; if ($5 != "-") { split($5, pa, ","); if ((id, pa[1]) in A) cP[id] = abs(A[id, pa[1]]) }
  typ[id] = ($6 == "") ? "other" : $6
}
END {
  sxy = 0; sxx = 0; nc = 0
  for (i = 1; i <= n; i++) { id = ids[i]; if ((id in refN) && typ[id] == "nitroxide" && infit[id]) { sxy += refN[id] * cN[id]; sxx += cN[id] * cN[id]; nc++ } }
  fac = (nc && sxx > 0) ? sxy / sxx : 1
  f = R "/epr_adducts.tsv"
  print "#id", "type", "n_N", "a_N_computed", "n_beta_H", "a_H_beta_computed", "n_NH", "a_NH_computed", "a_P_computed", "a_N_used", "a_H_used", "source_of_used_values", "a_D", "lines_H", "lines_D" > f
  for (i = 1; i <= n; i++) {
    id = ids[i]; nb = nB[id]; nn = nH[id]; ab = cB[id]; an = cH[id]; ap = cP[id]
    if (id in refN) { uN = refN[id]; src = "measured"; if (refH[id] != "-" && refH[id] != "") { if (nb) ab = refH[id]; else if (nn) an = refH[id] } }
    else if (typ[id] == "nitroxide" && nc) { uN = cN[id] * fac; src = sprintf("computed, a(N) x %.3f", fac) }
    else { uN = cN[id]; src = "computed, not calibrated" }
    pattern(uN, nN[id], nb, ab, nn, an, ap, 0); lh = np; write(id "_H", title(id, src, uN, nN[id], nb, ab, nn, an, ap, 0))
    ld = "NA"; aD = "NA"
    if (typ[id] == "nitroxide" && ((nb && ab != "") || (nn && an != ""))) { pattern(uN, nN[id], nb, ab, nn, an, ap, 1); ld = np; aD = sprintf("%.2f", GD * ((nb && ab != "") ? ab : an)); write(id "_D", title(id, src, uN, nN[id], nb, ab, nn, an, ap, 1)) }
    if (id in refN) { pattern(cN[id], nN[id], nb, cB[id], nn, cH[id], ap, 0); write(id "_H_calc", title(id, "computed, unmodified", cN[id], nN[id], nb, cB[id], nn, cH[id], ap, 0)) }
    print id, typ[id], nN[id], sprintf("%.2f", cN[id]), nb, (cB[id] != "" ? sprintf("%.2f", cB[id]) : "NA"), nn, (cH[id] != "" ? sprintf("%.2f", cH[id]) : "NA"), (ap != "" ? sprintf("%.2f", ap) : "NA"), sprintf("%.2f", uN), ((nb && ab != "") ? sprintf("%.2f", ab) : ((nn && an != "") ? sprintf("%.2f", an) : "NA")), src, aD, lh, ld > f
  }
  printf "EPR patterns written for %d radicals with an N-O group (line width %s G). Factor for the computed a(N) of nitroxides: %.3f, from %d measured ones.\n", n, LW, fac, nc
}' "$ROOT/epr_reference.tsv" "$R/epr_hfc.tsv" "$ROOT/epr_groups.tsv"
