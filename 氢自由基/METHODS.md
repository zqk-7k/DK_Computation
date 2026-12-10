# Computational methods

This file has two parts: a text that can go into the Methods section and the Supplementary Information, and the details behind it. Square brackets mark what has to be filled in from `results/versions.txt`, `results/summary.txt` and `results/epr_adducts.tsv` after the run. Reference details, and the measured values quoted for comparison in this file, are given as the authors of the package remember them and must be checked against the sources before use.

## Text for the Methods section

**Hydrogen-atom affinities.** All calculations were carried out with ORCA [version] [R1]. Starting geometries were generated from SMILES strings with OpenChemLib [R2] and pre-optimized with the MMFF94s+ force field; up to three conformers and the rotamers of hydroxyl and thiol groups were optimized with r2SCAN-3c [R3] in a conductor-like continuum model of water (CPCM) [R4], and the conformer of lowest energy was kept. Its geometry was re-optimized with tight criteria at the same level and characterized by a harmonic frequency calculation; a structure with an imaginary frequency was displaced along that mode and optimized again. Every optimized structure was checked for having kept the bonds of its starting structure. Thermal corrections to the enthalpy and to the Gibbs free energy at 298.15 K were taken from these frequencies in the quasi-rigid-rotor–harmonic-oscillator approximation [R5]. Electronic energies were computed with DLPNO-CCSD(T) [R6–R9] and the def2-TZVPP basis set [R10] with TightPNO thresholds, and corrected for the incompleteness of the basis set by the difference between RI-MP2 energies extrapolated to the basis-set limit from def2-TZVPP and def2-QZVPP [R11] and the RI-MP2/def2-TZVPP energy. Solvation free energies in water were obtained with the SMD model [R12] as the difference between ωB97M-V/def2-TZVPP [R13] energies with and without the solvent model, and converted to a standard state of 1 M. The free energy of the hydrogen atom in water was referred to the scale of ref. [R14], in which ½H₂(g) → H•(aq) is 52.8 kcal mol⁻¹, so that the standard potential of X + H⁺ + e⁻ → XH• versus the reversible hydrogen electrode follows from the bond dissociation free energy (BDFE) of XH• in water as E° = (BDFE − 52.8 kcal mol⁻¹)/(23.06 kcal mol⁻¹ V⁻¹). For reactions in which the hydrogen atom cleaves a bond, the free energy of liquid water and of dissolved HCl, HBr and HF among the products was obtained from the computed gas-phase free energy and the experimental free energy of transfer. Against [n] measured values the mean absolute deviation is [x] kcal mol⁻¹ for neutral species (Supplementary Table [X]). For the smallest species the local approximation was checked against canonical CCSD(T)/def2-TZVPP (mean absolute deviation of the reaction energies [x] kcal mol⁻¹) and the basis-set correction against DLPNO-CCSD(T)/def2-QZVPP ([x] kcal mol⁻¹).

**Stepwise pathways.** For each addition X + H• → XH•, the one-electron reduction potential of X, the pKa of XH•, the oxidation potential of XH• and the pKa of XH⁺ were estimated at the ωB97M-V/ma-def2-TZVPP [R15] level with SMD solvation, with geometries and thermal corrections of the ions from r2SCAN-3c/CPCM, a solvation free energy of the proton of −265.9 kcal mol⁻¹ and an absolute potential of the standard hydrogen electrode of 4.28 V [R16]. These values are estimates. Against [n] measured one-electron potentials and [n] measured pKa values the mean absolute deviations are [x] V and [y] units; the deviations are largest for small ions that carry their charge on one oxygen atom, which a continuum model solvates too weakly. Radical anions computed to lie negative of −2.6 V are probably not bound and are marked, as are ions that lost or formed a bond during the optimization. The corners are used to show how far uphill the intermediates of the stepwise routes lie, not as precise potentials; the potential of the concerted step is always the one obtained from the bond strength.

**EPR parameters.** Isotropic hyperfine coupling constants and g tensors of the radicals were computed with PBE0 [R17] and the EPR-II basis set [R18] (IGLO-II [R19] for P, S and Cl; def2-TZVPP for radicals that contain Br) in CPCM water at the r2SCAN-3c geometries. For nitroxide spin adducts the couplings of the β-hydrogen atoms, which interconvert rapidly in solution, were averaged. At a fixed geometry in a continuum solvent the nitrogen coupling of nitroxides is underestimated, because the out-of-plane motion of the nitrogen atom and the hydrogen bonds from water are not included (DMPO–H: computed 10.8 G, measured 16.6 G). Computed nitrogen couplings of nitroxides without a measured value were therefore multiplied by a factor of [f], fitted to [n] nitroxides with known couplings (Supplementary Table [X]). The coupling of a deuteron follows from that of the proton at the same position through the ratio of the nuclear g factors, a(D) = 0.1535 a(H). The spectrum of DMPO–D was simulated to first order with a Lorentzian first-derivative line shape from the measured couplings of DMPO–H with one of the two β-hydrogen atoms replaced by a deuteron (a_N = 16.6 G, a_H = 22.5 G, a_D = 3.45 G; 18 lines of equal intensity where DMPO–H has 9 lines in the ratio 1:1:2:1:2:1:2:1:1).

## Details

### Sequence of calculations for one species

| Step | ORCA keywords | Purpose |
|---|---|---|
| c1 … cN | `r2SCAN-3c Opt TightSCF CPCM(Water)` | every starting conformer; the lowest is kept |
| optfreq | `r2SCAN-3c TightOpt Freq DefGrid3 TightSCF CPCM(Water)` | geometry, frequencies, thermal corrections |
| tz, smd | `wB97M-V def2-TZVPP TightSCF`, without and with `CPCM(Water)` and `smd true` | solvation free energy |
| tzd, smdd | the same with `ma-def2-TZVPP` | stepwise pathways |
| epr | `PBE0 EPR-II TightSCF CPCM(Water)`, `%eprnmr gtensor true, Nuclei = all … { aiso, adip }` | hyperfine couplings, g tensor, spin density (radicals) |
| mp2tz, mp2qz | `RI-MP2 def2-TZVPP def2-TZVPP/C RIJCOSX def2/J TightSCF`, the same with def2-QZVPP | basis-set correction |
| cc | `DLPNO-CCSD(T) def2-TZVPP def2-TZVPP/C RIJCOSX def2/J TightPNO TightSCF` | electronic energy |
| can, ccqz | `CCSD(T) def2-TZVPP TightSCF`; DLPNO-CCSD(T)/def2-QZVPP | checks, species with up to three non-hydrogen atoms |

Optimizations run with `%geom MaxIter 500`. Derived species (X plus an electron, XH minus an electron) start from the optimized geometry of their parent and get the steps optfreq, tzd and smdd. For the hydrogen atom, Hartree–Fock is exact, and its energy is extrapolated like the Hartree–Fock part of the molecules. If the TightPNO calculation of a species cannot be completed, NormalPNO is used and the species is flagged (`NormalPNO:` in the tables). The triples correction is the default semicanonical one of ORCA, (T0).

### Formulas

- Basis-set limit from def2-TZVPP (X = 3) and def2-QZVPP (Y = 4), as in ORCA's `Extrapolate(3/4,def2)`: E_SCF(∞) = E_Y + (E_Y − E_X)/(exp(7.88(√Y − √X)) − 1); E_corr(∞) = (Y^2.97 E_Y − X^2.97 E_X)/(Y^2.97 − X^2.97).
- Composite electronic energy: E = E[DLPNO-CCSD(T)/TZ] + (E[MP2/∞] − E[MP2/TZ]).
- Gas-phase free energy at 1 atm: G = E + (G − E_el) from the frequency calculation; the thermal correction of the structure optimized in the continuum is used for the gas phase as well. Hydrogen atom: E + 1.481 − 8.175 kcal mol⁻¹.
- Free energy in water at 1 M: G_aq = G + (E[ωB97M-V, SMD] − E[ωB97M-V, gas]) + 1.89 kcal mol⁻¹. Hydrogen atom: G + 4.24 kcal mol⁻¹ (ref. R14: 52.8 − 48.6).
- Liquid water: G − 2.05 kcal mol⁻¹. Dissolved HCl and HBr as H⁺ and X⁻ at pH 0: G − 8.58 and G − 12.09. Undissociated HF: G − 5.64. These numbers come from tabulated standard free energies of formation.
- Reactions written with an additional proton (anions that lose water) use G_aq(H⁺) = −6.28 − 265.9 + 1.89 = −270.29 kcal mol⁻¹ and refer to pH 0. Versus RHE their potential shifts by −59 mV per pH unit.
- Stepwise corners: E(X/X⁻) = −[G_aq(X⁻) − G_aq(X)]/F − 4.28 V; pKa(XH) = [G_aq(X⁻) + G_aq(H⁺) − G_aq(XH)]/(RT ln 10); and the analogous expressions for XH⁺.
- Hyperfine couplings: a/G = A/MHz ÷ (1.39962 g_iso).

### Stepwise corners: why their sum is not the value of the scale

Going around the square, E(X/X⁻) + 0.0592 pKa(XH) and E(XH⁺/XH) + 0.0592 pKa(XH⁺) must both equal the potential of X + H⁺ + e⁻ → XH. In `square.tsv` this sum (`E_sum_of_corners_V`) is given next to the value of the scale (`E_scale_V_vs_RHE`), and it is lower by about 0.15 V for every reaction. The reason is known and systematic. The corners are built from the measured free energies of the proton and of the electron at the hydrogen electrode. With exact energies these are consistent with the constant 52.8 kcal mol⁻¹ of the scale to within 0.1 kcal mol⁻¹. The density functional, however, places hydrogen too high in absolute energy: −0.4941 hartree for the free atom instead of −0.5, which is 3.7 kcal mol⁻¹ or 0.16 V, and nearly the same amount for hydrogen bound in a molecule. A bond strength does not feel this, because the error is on both sides; a hydrogen atom assembled from a proton and an electron does.

What follows for the use of the numbers:

- The potential of the concerted step is the value of the scale. Do not replace it by the sum of the corners.
- If a closed square is needed for a figure, keep the scale value on the diagonal and say that the corners are density-functional estimates.
- In the one case checked against experiment so far (formaldehyde), the radical anion is computed 0.2 to 0.4 V too hard to form and the pKa of •CH₂OH 4 units too high; the cation CH₂OH⁺ comes out with a pKa of −18, which is very probably much too acidic (protonated simple carbonyl compounds are usually placed between about −3 and −10). Both are the known weakness of a continuum model for small ions with the charge on oxygen. The summary lists the deviations for all corners with measured values, so that a correction by class of compound can be made afterwards from the same data.

### EPR: what the calculation can and cannot give

- Hydrogen and carbon couplings of the two carbon-centred radicals of the self-test are reproduced to about 10 % (HCO•: a(H) computed 126 G, measured about 135 G; •CH₂OH: a(13C) computed 43 G, measured about 47 G).
- The nitrogen coupling of nitroxides is computed about one third too small (DMPO–H: 10.8 G against 16.6 G) for the reasons given above. For H₂NO•, whose nitrogen moves far out of the plane, the static values are further off (a(N) 6.9 G against 11.9 G; a(H) 15.3 G against 11.9 G). The pattern of a spin adduct (which nuclei, how many lines, which intensity ratios) does not depend on this; the positions of the lines do.
- For this reason `epr_reference.tsv` holds measured couplings of DMPO–H, TEMPO, 4-hydroxy-TEMPO, 4-oxo-TEMPO, di-tert-butyl nitroxide and H₂NO•. Where a measured value exists, the spectra are drawn with it; the pattern from the unmodified computed values is written next to it (`<id>_H_calc`). For the other dialkyl nitroxides (type `nitroxide` in `epr_groups.tsv`) the computed a(N) is multiplied by one factor fitted to the measured dialkyl nitroxides; H₂NO• is not used for the fit. Radicals of the type `other` (NO₂•, adducts of nitro compounds, aryl and acyl nitroxides, nitronyl nitroxides) are left as computed.
- The deuterium analogue is written only for the type `nitroxide`, where the hydrogen that was added is a β-hydrogen (spin adducts of nitrones) or the N–H hydrogen (adducts of nitroso compounds, H₂NO•).
- The values in `epr_reference.tsv` are the commonly quoted ones. Replace them by the couplings read from the authors' own spectra and run `bash bin/epr_spectra.sh` again; no new ORCA calculation is needed. The line width is the first argument (default 0.7 G).

### What is returned

`scale.tsv` and `scale_sorted.tsv` (bond enthalpies, free energies and potentials at both levels, with deviations from measured values and flags), `square.tsv` (stepwise corners, their sum and the scale value), `validation.tsv` (DLPNO against canonical CCSD(T); MP2 against DLPNO basis-set increments), `summary.txt` (statistics), `energies.tsv`, `thermo.tsv` (zero-point energies, thermal corrections, lowest frequencies, point group and symmetry number, ⟨S²⟩, and the check of the bonds), `diagnostics.tsv` (T1, ⟨S²⟩, triples), `epr_g.tsv`, `epr_hfc.tsv`, `spin.tsv`, `epr_adducts.tsv`, `epr_spectra/`, `conformers.tsv`, `xyz_opt/` (Cartesian coordinates for the Supplementary Information), `hess/` (Hessians, from which isotope effects can be computed later without new electronic-structure calculations), `raw_outputs.tar.gz`, `spin_density_cubes.tar.gz`, `versions.txt` (program version, settings, core-hours).

Flags in the tables: `ion` (a charged species takes part), `imag:<id>` (an imaginary frequency remained), `NormalPNO:<id>`, `bonds_changed:<id>` (the optimized structure is not the molecule that was drawn: look at it before using the number).

### Known limits, to be stated in the paper

- One electronic-structure method for solvation (a continuum model). Small or multiply charged ions are described poorly; reactions that involve ions are flagged `ion` and their statistics are given separately.
- The conformer search is limited to force-field conformers and hydroxyl rotamers.
- The symmetry number in the rotational entropy is the one ORCA finds for the optimized structure (`thermo.tsv`); for a highly symmetric molecule whose structure came out slightly distorted it can be too small, which changes G by RT ln of the ratio.
- Aldehydes that are hydrated in water (formaldehyde, glyoxal) are computed as the free carbonyl compounds.
- The potentials are standard potentials for equal concentrations of acceptor and adduct. They say what is permitted, not how fast it happens.
- Hydrogen on the electrode is not part of these calculations. It enters through the relation between potential and bond strength of ref. R14.
- Nitrogen couplings of nitroxides and the stepwise corners: see the two sections above.

## References

- R1. Neese, F. Software update: the ORCA program system, version 5.0. *WIREs Comput. Mol. Sci.* **12**, e1606 (2022). For ORCA 6: Neese, F. *WIREs Comput. Mol. Sci.* **15**, e70019 (2025).
- R2. Sander, T., Freyss, J., von Korff, M. & Rufener, C. DataWarrior: an open-source program for chemistry aware data visualization and analysis. *J. Chem. Inf. Model.* **55**, 460–473 (2015). Force field: Halgren, T. A. *J. Comput. Chem.* **17**, 490–519 (1996).
- R3. Grimme, S., Hansen, A., Ehlert, S. & Mewes, J.-M. r2SCAN-3c: a "Swiss army knife" composite electronic-structure method. *J. Chem. Phys.* **154**, 064103 (2021).
- R4. Barone, V. & Cossi, M. Quantum calculation of molecular energies and energy gradients in solution by a conductor solvent model. *J. Phys. Chem. A* **102**, 1995–2001 (1998).
- R5. Grimme, S. Supramolecular binding thermodynamics by dispersion-corrected density functional theory. *Chem. Eur. J.* **18**, 9955–9964 (2012).
- R6. Riplinger, C. & Neese, F. An efficient and near linear scaling pair natural orbital based local coupled cluster method. *J. Chem. Phys.* **138**, 034106 (2013).
- R7. Riplinger, C., Sandhoefer, B., Hansen, A. & Neese, F. Natural triple excitations in local coupled cluster calculations with pair natural orbitals. *J. Chem. Phys.* **139**, 134101 (2013).
- R8. Saitow, M., Becker, U., Riplinger, C., Valeev, E. F. & Neese, F. A new near-linear scaling, efficient and accurate, open-shell domain-based local pair natural orbital coupled cluster singles and doubles theory. *J. Chem. Phys.* **146**, 164105 (2017).
- R9. Guo, Y., Riplinger, C., Liakos, D. G., Becker, U., Saitow, M. & Neese, F. Linear scaling perturbative triples correction approximations for open-shell domain-based local pair natural orbital coupled cluster singles and doubles theory. *J. Chem. Phys.* **152**, 024116 (2020).
- R10. Weigend, F. & Ahlrichs, R. Balanced basis sets of split valence, triple zeta valence and quadruple zeta valence quality for H to Rn. *Phys. Chem. Chem. Phys.* **7**, 3297–3305 (2005).
- R11. Neese, F. & Valeev, E. F. Revisiting the atomic natural orbital approach for basis sets. *J. Chem. Theory Comput.* **7**, 33–43 (2011). Two-point formula: Helgaker, T., Klopper, W., Koch, H. & Noga, J. *J. Chem. Phys.* **106**, 9639–9646 (1997).
- R12. Marenich, A. V., Cramer, C. J. & Truhlar, D. G. Universal solvation model based on solute electron density. *J. Phys. Chem. B* **113**, 6378–6396 (2009).
- R13. Mardirossian, N. & Head-Gordon, M. ωB97M-V: a combinatorially optimized, range-separated hybrid, meta-GGA density functional with VV10 nonlocal correlation. *J. Chem. Phys.* **144**, 214110 (2016).
- R14. Agarwal, R. G. et al. Free energies of proton-coupled electron transfer reagents and their applications. *Chem. Rev.* **122**, 1–49 (2022).
- R15. Zheng, J., Xu, X. & Truhlar, D. G. Minimally augmented Karlsruhe basis sets. *Theor. Chem. Acc.* **128**, 295–305 (2011).
- R16. Kelly, C. P., Cramer, C. J. & Truhlar, D. G. Aqueous solvation free energies of ions and ion–water clusters based on an accurate value for the absolute aqueous solvation free energy of the proton. *J. Phys. Chem. B* **110**, 16066–16081 (2006).
- R17. Adamo, C. & Barone, V. Toward reliable density functional methods without adjustable parameters: the PBE0 model. *J. Chem. Phys.* **110**, 6158–6170 (1999).
- R18. Barone, V. in *Recent Advances in Density Functional Methods, Part I* (ed. Chong, D. P.) 287–334 (World Scientific, 1995).
- R19. Kutzelnigg, W., Fleischer, U. & Schindler, M. in *NMR Basic Principles and Progress* Vol. 23, 165–262 (Springer, 1990).
- Measured values used for comparison: ref. R14; Armstrong, D. A. et al. Standard electrode potentials involving radicals in aqueous solution: inorganic radicals (IUPAC Technical Report). *Pure Appl. Chem.* **87**, 1139–1150 (2015); Schwarz, H. A. & Dodson, R. W. Reduction potentials of CO₂⁻ and the alcohol radicals. *J. Phys. Chem.* **93**, 409–414 (1989). Measured hyperfine couplings: Buettner, G. R. Spin trapping: ESR parameters of spin adducts. *Free Radic. Biol. Med.* **3**, 259–303 (1987).
