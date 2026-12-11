# Electronic-structure analysis (from DFT wavefunctions)

Run the analysis on the R, TS, and P confirmed by DFT (and on IRC points if needed), at the geometry level (M06-2X/6-31G(d,p) in SMD by default). Only the three Fukui inputs use the single-point basis (6-311++G(d,p)), because they include an anion. Write inputs with `qcinput.py … analysis` and read outputs with `scripts/elec.py`. No external analysis program (Multiwfn, NBO 7) is used.

## Analyses available in each program

| Analysis | Gaussian 16 | ORCA 6.1.1 |
|---|---|---|
| NPA charges, NBO (hybrids, lone pairs, second-order perturbation energies of donor–acceptor pairs) | `pop=nbo` (the bundled NBO 3.1) | Not available (`! NBO` needs an external NBO program; without `NBOEXE` it skips the analysis and ends normally) |
| Hirshfeld charges | `pop=hirshfeld` | `! Hirshfeld` |
| CM5 charges | In the same table as `pop=hirshfeld` | — |
| MBIS and CHELPG charges | Not run | `! MBIS CHELPG` |
| Bond orders | Wiberg (`pop=nboread` with `$nbo bndidx $end`) | Mayer (printed by default, 0.1 and above) |
| Orbital energies, HOMO and LUMO | Eigenvalues in the output | `ORBITAL ENERGIES` in the output |
| Cubes of orbitals, electron density, and spin density | `formchk` and `cubegen` ([gaussian.md](gaussian.md)) | `%plots` in the input (written by `analysis`) |
| Electrostatic potential cube | `cubegen 1 Potential=SCF` | `orca_plot` ([orca.md](orca.md)) |
| Localized orbitals (IBO) | — | `%loc LocMet IAOIBO end` |
| QTAIM, noncovalent interaction (NCI) plots | Not available | Not available |

When NBO is needed, run Gaussian. In a project that uses only ORCA, use Hirshfeld charges and Mayer bond orders. Do not mix charge schemes within one table. Mulliken and Löwdin charges depend strongly on the basis set; do not base conclusions on them. Mayer bond orders also change with basis sets that contain diffuse functions (C≡N of HCN: 3.00 with 6-31G(d,p), 2.69 with 6-311++G(d,p)).

## elec.py

```bash
python $S/elec.py summary ts_ana.log                     # orbitals, dipole, <S^2>, charges, bond orders
python $S/elec.py table r_ana.out ts_ana.out p_ana.out --scheme hirshfeld --pairs 3-11,4-14
python $S/elec.py nbo ts_ana.log --top 15 --min 2.0      # second-order perturbation energies from Gaussian NBO
python $S/elec.py fukui x_n.out x_an.out x_cat.out --scheme hirshfeld
python $S/elec.py distort --ts ts_sp.out --frag-ts a_ts.out b_ts.out --frag-opt a.out b.out
```

- Atom indices start at 1 and follow the order of the input XYZ.
- `table` puts several structures with the same atom order (R, TS, P, IRC points) side by side: charges, and bond orders and distances of the given pairs.

## Changes in charges and bond orders (synchrony of bond formation and breaking)

Run `analysis` on R, TS, and P, or on IRC points (for ORCA, the structures from splitting `<name>_IRC_F_trj.xyz` and `_IRC_B_trj.xyz` with `qcout.py split`; for Gaussian, the table and structures from `qcout.py irc`), and line up the bond orders of the forming and breaking bonds with `elec.py table --pairs`. Quantify how far the TS has advanced and how synchronous it is with `rxncoord.py sync` ("Concerted, stepwise, and synchronous" in [reaction-coordinate.md](reaction-coordinate.md)).

## Frontier orbitals

The HOMO and LUMO in `summary` are Kohn–Sham orbital energies and depend on the functional. To discuss them as indicators of oxidation or reduction, use the vertical ionization energy and electron affinity below instead. For orbital shapes, render the cubes. For the orbital pairs of a bimolecular reaction, compare the HOMO and LUMO of each separated reactant with the orbitals of the fragments at the TS geometry.

## Fukui functions and reactivity indices

`qcinput.py … fukui` writes inputs for the neutral, the anion (one more electron), and the cation (one fewer electron) at the same geometry. `elec.py fukui` gives:

- Vertical ionization energy IP = E(N−1) − E(N), electron affinity EA = E(N) − E(N+1), chemical potential μ = −(IP + EA)/2, hardness η = IP − EA, and electrophilicity index ω = μ²/(2η).
- Atomic Fukui functions: f⁺ = q(N) − q(N+1) (sites open to nucleophilic attack), f⁻ = q(N−1) − q(N) (sites open to electrophilic attack), their average f⁰, and f⁺ − f⁻.

For HCN (Gaussian), IP was 13.59 eV in the gas phase (ωB97X-D/def2-TZVPP) and 10.34 eV in water (default level, `--solvent water`). Values with `--solvent` are solution values; drop `--solvent` to compare with gas-phase experiments. For molecules whose anion is unbound (negative EA), f⁺ and ω depend on the basis set; treat them as indicative only. For open-shell systems, set the ion multiplicities with `--ion-mult`.

## Distortion/interaction (activation strain)

Split the barrier of a bimolecular reaction into the energy to distort the reactants into their TS shapes and the interaction between the distorted reactants.

```bash
# Single points on fragments cut from the TS (split by atom index; give charge and multiplicity per fragment)
python $S/qcinput.py orca sp ts.xyz --atoms 1-12  -q 0 -m 1 --solvent toluene --name a_ts
python $S/qcinput.py orca sp ts.xyz --atoms 13-20 -q 0 -m 1 --solvent toluene --name b_ts
# Prepare single points on the optimized fragments (a.out, b.out) and on the TS (ts_sp.out) at the same level
python $S/elec.py distort --ts ts_sp.out --frag-ts a_ts.out b_ts.out --frag-opt a.out b.out
```

Distortion = E(fragment at the TS geometry) − E(optimized fragment); interaction = E(TS) − Σ E(fragments at the TS geometry). Their sum equals the electronic-energy barrier from the separated reactants. When fragments are cut across a covalent bond (an intramolecular reaction), decide how to treat the cut first (the script does not cap it with H).

## Following electron flow with localized orbitals (only when needed)

Running ORCA single points with `%loc LocMet IAOIBO end` at each IRC point prints `LOCALIZED MOLECULAR ORBITAL COMPOSITIONS`, which shows on which atoms each localized orbital sits (0.95 or more on one atom is a lone pair or core; 0.85 or more on two atoms together is a bond). An orbital that changes atoms along the IRC corresponds to one curly arrow. The `IAO PARTIAL CHARGES` printed in this section exclude the core; do not use them as charges.

## Checks performed

For HCN: in Gaussian, NPA, Hirshfeld, CM5, Wiberg, second-order perturbation energies, cubes (orbitals, density, electrostatic potential, spin density), and the three Fukui inputs; in ORCA, Hirshfeld, MBIS, CHELPG, Mayer, `%plots` cubes, the electrostatic potential from `orca_plot`, and IBO localization (2026-12-04). `distort` was run on outputs of both programs for the water dimer; the sum of distortion and interaction equaled the interaction energy measured from two separated water molecules.
