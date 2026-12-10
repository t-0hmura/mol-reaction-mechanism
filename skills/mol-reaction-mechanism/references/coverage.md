# What has been run and checked

For each procedure of this skill, including the reaction-coordinate procedures, this page shows whether its inputs have been run. The checks used small systems (HCN ⇌ HNC, water dimer, H₂, n-butane; 2026-12-04, ORCA 6.1.1, Gaussian 16 C.02, CREST 3.0.2, xtb 6.7.1). The input formats were checked with ωB97M-V, ωB97X-D, and def2 basis sets, and HCN ⇌ HNC was run in water at the default level (M06-2X/6-311++G(d,p)//M06-2X/6-31G(d,p), SMD). The whole workflow was run end to end on the aromatic Claisen rearrangement (2026-12-05; "End-to-end test" at the end).

Status: **checked** means the inputs were run and the scripts read the outputs. **Procedure only** means the procedure is written but no calculation was run (including decision procedures). **Not run** means the input format has not been run; run one input and read its output before relying on it.

## 0 Preparation and reaction coordinate

| Procedure | Status | Where |
|---|---|---|
| The reaction (structures, charge, multiplicity, protonation states, stereochemistry) | Procedure only | SKILL.md, "Preparation" |
| Experimental conditions and quantities to compare | Procedure only | SKILL.md, "Preparation" |
| Listing mechanism hypotheses | Procedure only | [reaction-coordinate.md](reaction-coordinate.md) |
| Level of theory | Default given; the user decides changes | SKILL.md, "Level of theory" |
| Bond changes → scan specification and atoms to hold (`rxncoord.py bonds`) | Checked (HCN ⇌ HNC, aromatic Claisen structures; agrees with `pdb2reaction bond-summary`) | reaction-coordinate.md |
| Order hypotheses (concerted and staged scans) | Procedure only (checked up to the output of the scan specifications) | reaction-coordinate.md |
| Candidate reactive sites (Fukui functions, NBO) | Procedure only (reading the three Fukui outputs and the NBO of a complex is checked) | reaction-coordinate.md |
| Projection of the imaginary mode (`rxncoord.py mode`) | Checked (TSs of HCN ⇌ HNC and the aromatic Claisen, ORCA and Gaussian) | reaction-coordinate.md |
| Synchronicity (`rxncoord.py sync`) | Checked (HCN ⇌ HNC and the aromatic Claisen; Wiberg bond orders from Gaussian, Mayer bond orders from ORCA) | reaction-coordinate.md |

## 1 Conformer search

| Procedure | Status | Where |
|---|---|---|
| Conformers of reactants, products, and intermediates | Checked (n-butane, force field; allyl phenyl ether, GFN2-xTB with ALPB) | [conformers.md](conformers.md) |
| Complex search (`-nci`) | Checked (HCN and water). `xtb dock` aborts, so it is not used | conformers.md |
| Pruning (`-cregen`, `qcout.py split`) | Checked, including MLIP reoptimization and re-ranking (four conformers of allyl phenyl ether) | conformers.md |
| TS conformers (`-constrain`, `-cinp`) | Checked (restrained search on n-butane; the MLIP TS of the aromatic Claisen, one conformer, with the held distances kept within 0.02 Å; five conformers for the TS of the Claisen rearrangement of chorismate: two chairs, three boats) | conformers.md |
| Enumerating tautomers and protonation states (`-tautomerize`, `-protonate`) | Not run | conformers.md |

## 2 MLIP (pdb2reaction)

| Procedure | Status | Where |
|---|---|---|
| Initial path, TS optimization, IRC, splitting into steps | The pdb2reaction documentation is the reference. Endpoint mode (`all … --tsopt --thermo`) checked on the aromatic Claisen; Scan-list mode (multistage, splitting with `--refine-path`) and TS-only mode checked on the 11-reaction test (below) | [mlip.md](mlip.md) |
| Choosing candidates for DFT | Procedure only (the user decides the window) | mlip.md |
| Checking the range of the MLIP | Procedure only | mlip.md |
| Solvent in the MLIP stage (`--solvent`) | Checked (11-reaction test, water and n-hexane, including the fix for xTB failing to converge) | mlip.md |
| Fixes when a stage does not come out | Checked (11-reaction test) | mlip.md |

## 3 DFT

| Procedure | ORCA | Gaussian | Where |
|---|---|---|---|
| Optimization and frequencies (minima) | Checked | Checked | [orca.md](orca.md), [gaussian.md](gaussian.md) |
| TS optimization (Hessian first) | Checked (numerical and analytic) | Checked (`calcfc`, `rcfc`) | Same |
| IRC | Checked (reading the Hessian, trajectories and end files in both directions, the table at the end of the output, the message at the step limit) | Checked (`recorrect=never`; an IRC without it aborted on the aromatic Claisen) | Same |
| Wavefunction stability, ⟨S²⟩ | Checked (HCN, stretched H₂) | Checked (same) | Same |
| Order of spin states | Procedure only | Procedure only | orca.md |
| Single points with a larger basis (6-311++G(d,p), def2-TZVPP) | Checked | Checked | Same |
| DLPNO-CCSD(T) | Checked (default settings) | — | orca.md |
| BSSE (counterpoise) | Not run | Checked (water dimer, gas phase; cannot be combined with SMD) | gaussian.md |
| Optimization, frequencies, TS, IRC, single points, analysis, and stability in SMD (the default scheme) | Checked (HCN ⇌ HNC in water; aromatic Claisen in toluene; the IRC ends have the bonds of the reactant and product) | Checked (same) | Same |
| Basis sets for Zn and Br (6-31G(d,p) and 6-311++G(d,p); single points of Zn²⁺ and HBr) | Zn checked; no 6-31G(d,p) for Br | Checked | Same |
| Per-element basis sets (`--elem-basis`) | Checked (def2-TZVP on Zn, single point); SDD cannot be used | Checked (SDD basis and ECP on Zn; optimization, TS, IRC, single point, analysis, stability, and Fukui of [Zn(OH₂)]²⁺) | Same |
| The 15 SMD solvent names | Checked | Checked | Same |
| Models with explicit solvent molecules | Procedure only | Procedure only | [thermo.md](thermo.md) |
| Bond scans and constraints, QST2/QST3, NEB-TS | Not run | Not run | Same |
| Heavy elements (ECP), open-shell transition metals | Not run | Not run | Same |

## 4 Free energies, diagrams, and kinetics

| Procedure | Status | Where |
|---|---|---|
| Thermal corrections (zero-point energy, thermal correction, entropy) against the printed values of both programs | Checked (Gaussian: HCN, TS, HNC, water dimer; ORCA: the same four; within 5×10⁻⁷ hartree) | thermo.md |
| quasi-RRHO, another temperature, 1 atm → 1 M, symmetry numbers | Checked | thermo.md |
| Boltzmann average of conformers (`a|b`), sums of separated molecules (`a+b`), warnings for atom and charge balance | Checked (an ensemble of two identical entries gives −RT ln 2; the average of four allyl phenyl ether conformers) | thermo.md |
| Solvation schemes (a), (b), (c) | Checked (reading the columns); (c) is the default | thermo.md |
| Energy diagrams (`pdb2reaction energy-diagram`) | Checked | thermo.md |
| Eyring rate constants, Wigner factor | Checked | thermo.md |
| Kinetic isotope effects | Not run | thermo.md |
| Selectivity (Curtin–Hammett), energetic span | Procedure only | thermo.md |
| Error estimates | Procedure only (the user decides what to compare) | thermo.md |

## 5 Electronic-structure analysis

| Procedure | ORCA | Gaussian | Where |
|---|---|---|---|
| Hirshfeld charges | Checked | Checked (CM5 too) | [analysis.md](analysis.md) |
| NPA charges, NBO (second-order perturbation energies) | Not available | Checked (HCN, water dimer) | analysis.md |
| MBIS and CHELPG charges | Checked | Not run | analysis.md |
| Bond orders | Checked (Mayer) | Checked (Wiberg) | analysis.md |
| Orbital energies, HOMO and LUMO cubes, electron density cube | Checked | Checked | orca.md, gaussian.md |
| Electrostatic potential cube | Checked (`orca_plot`) | Checked (`cubegen`) | Same |
| Spin density cube | Not run | Checked | Same |
| Fukui functions, vertical ionization energy and electron affinity | Checked | Checked | analysis.md |
| Distortion/interaction (`elec.py distort`) | Checked (water dimer) | Checked (water dimer; the sum equals the interaction energy) | analysis.md |
| IBO localized orbitals | Checked (up to the localization) | — | analysis.md |
| Density differences, QTAIM, NCI plots | Not available, not run | Not available, not run | analysis.md |
| Identifying intermediates by NMR or IR | Not run | Not run | — |

## 3 DFT stage: pdb2reaction (`-b dft`)

| Procedure | Status | Where |
|---|---|---|
| TS optimization, IRC, optimization of both ends, frequencies, single points (M06-2X, SMD water, analytic Hessian) | Checked (NH3 inversion, CPU and GPU; imaginary frequency and barrier agree with Gaussian and ORCA) | [pdb2reaction-dft.md](pdb2reaction-dft.md) |
| Free energy (the `thermochemistry` of `freq` plus the single point) | Checked (reading the keys) | pdb2reaction-dft.md |
| TS optimization in the 11-reaction test | Checked (one run that did not converge in Gaussian also did not converge in pdb2reaction) | pdb2reaction-dft.md |

## 6 Records and report

| Procedure | Status | Where |
|---|---|---|
| Energy table (`thermo.py -o`) | Checked | thermo.md |
| Figures (structures, orbitals, mechanism scheme) | — | SKILL.md, "Report" |
| Checklist before handing results over | Procedure only | SKILL.md, "Report" |

## 11-reaction test (MLIP stage)

Scan-list mode and TS-only mode were run on 11 test reactions (16 systems of 7–48 atoms, 25 stages that search for a TS; anions, radicals, and Zn complexes included). Enzyme reactions were reduced to small models that keep only the part where bonds change (2026-12-05, UMA-S-1.2.1 with the xTB ALPB correction, on GPU). The DFT stage is in the next section.

- In 23 of the 25 stages, the TS passed the three points of "Pass criteria" in [mlip.md](mlip.md) (31 TSs).
- 11 stages passed with the first specification. 5 passed with one change only: a higher xTB electronic temperature. 6 passed after the scan specification was revised (another order hypothesis, a reorientation stage, `--refine-path`). The remaining stage passed with TS-only mode on a conformer from the TS conformer search.
- No TS was found for 2 stages. For the deprotonation in the BezA model, the IRC ends were as intended, but the TS optimization converged to a point with three imaginary modes (MEP barrier 1 kcal/mol). For the ligand exchange in the carbonic anhydrase model, dissociation climbed all the way and the path had no saddle.
- Each system took 2–54 min (one GPU, 8 threads).

## 11-reaction test (DFT stage)

The 30 TSs that passed the MLIP stage (one duplicate removed) and the BezA step with no MLIP TS were run in Gaussian at the default level (M06-2X/6-311++G(d,p)//M06-2X/6-31G(d,p), SMD; for the carbonic anhydrase model, M06 with SDD on Zn), and three reactions (SET7/9, chorismate mutase, aldol condensation) in ORCA as well (2026-12-05 to 2026-12-08, CPU, 8 threads per run). The minima were the 32 separated reactants used as the reference for barriers, 12 reactant conformers of chorismate, and 3 for the ligand exchange.

- TS optimization: of 31 Gaussian runs, 17 converged on the first run, 4 after a rerun, and 10 did not converge ("When a TS optimization does not converge" in [gaussian.md](gaussian.md)). Of 7 ORCA runs, 5 converged on the first run and 2 after a rerun.
- All pass criteria were met by 15 Gaussian runs and 5 ORCA runs. Of the converged TSs, 8 (6 Gaussian, 2 ORCA) had IRC ends that connected states other than the MLIP ends (HheC, chymotrypsin, and aldol condensation in the table below).
- ΔG‡ (from the reactant-side IRC end) differed between the two programs by 0.2–1.3 kcal/mol (SET7/9, chorismate, steps 1, 2, and 5 of the aldol condensation).
- Of the minima, 30 of the 32 separated reactants and all 12 chorismate conformers converged. Four of the six minima of Zn complexes did not converge on a flat surface ("Minima on a flat surface" in [gaussian.md](gaussian.md)).

| Reaction | DFT result (Gaussian; G from the sum of separated reactants at 1 M, kcal/mol) |
|---|---|
| BezA | Step 1 (methyl transfer) passed after the IRC ends were reoptimized. TS G 41.5; the three-molecule complex lies 13.0 above the separated reactants. Step 2 (the deprotonation with no MLIP TS) moved to the reactant side within 5 steps of TS optimization and did not converge |
| Orf30 | Both steps passed. TS G 25.4 and 25.9 |
| 4-OT | Step 1 passed (TS G 16.0). In step 2, TS optimization moved to the product side within a few steps and did not converge |
| HheC | TS G 25.2. At the reactant-side IRC end, the H returns from the phenol to the substrate O; H transfer and epoxide formation are concerted at one TS (as in the paper). A small imaginary mode (−15 cm⁻¹) remained at the product-side end even after displacement and reoptimization |
| SET7/9 | Passed. TS G 26.8 (ORCA 26.9) |
| Chorismate mutase | Passed. The chair TS is lowest, 27.0 above the lowest reactant conformer (27.4 between Boltzmann averages of conformers); the boat is 31.4. The 12 reactant conformers became 7 distinct structures after DFT optimization |
| Chymotrypsin | In 5 of 8 steps, TS optimization did not converge, and the 3 converged ones did not connect the intended steps. Water addition to the acyl enzyme became a TS where H transfer from water to His and C–O formation are concerted (36.6). The other two are shallow saddles with both ends on the reactant side (barriers 0.6 and 1.0) |
| Aldol condensation | Steps 1, 2, and 5 passed in both programs (TS G 19.0, 13.2, 12.9). Step 3 (protonation of the alkoxide) is a shallow saddle with both ends on the reactant side (barrier 0.0–1.7). In step 4 (the second deprotonation), the C–H hydrogen transfer is as intended (TS G 9.6), and the reactant-side end differs only in the position of an H between two O atoms |
| Radical addition of HBr | The two H-abstraction steps passed (TS G 5.3 and 9.6). The Br addition moved from the reactant side to the product side during TS optimization and did not converge. ΔG of O–O homolysis of dimethyl peroxide is 22.2 |
| Carbonic anhydrase II | The two TSs (OH attack on CO₂, H transfer from water to imidazole) did not converge. The first stayed in the TS region for all 390 steps (a flat mode). Only 1 of the 3 minima of the ligand exchange converged |

## End-to-end test

The workflow from the reaction coordinate to the energy diagram was run in one pass on the aromatic Claisen rearrangement (allyl phenyl ether → 6-allylcyclohexa-2,4-dienone; 20 atoms, neutral, singlet, in toluene) (2026-12-05, 8 threads and an RTX 5080; default M06-2X/6-311++G(d,p)//M06-2X/6-31G(d,p), SMD(toluene)). Every stage passed.

| Stage | Result | Time |
|---|---|---|
| Reaction coordinate (`rxncoord.py bonds`) | Forming C2–C17, breaking C12–O14; atoms to hold in the TS conformer search: 2,12,14,17 | — |
| Conformer search (reactant, GFN2-xTB, ALPB) | Five conformers. The four within 3 kcal/mol were reoptimized with the MLIP (all four distinct) and all passed to DFT | 79 s |
| MLIP (`pdb2reaction all`, Endpoint mode, UMA) | `scientific_status: success`; one imaginary mode at the TS (−564 cm⁻¹); the IRC ends are the reactant and product | 7 min |
| TS conformer search (MLIP TS, restrained) | One conformer (the same structure as the input TS) | 2 min |
| DFT minima and TS | In both programs, the reactant, the product, and the four conformers have no imaginary mode, and the TS has one (Gaussian −572, ORCA −573 cm⁻¹). In `rxncoord.py mode`, the forming and breaking bonds rank first and second, and `as_expected` is `yes` | 4–13 min each |
| TS wavefunction stability | Stable in both programs | Within 6 min |
| IRC and optimization of both ends | Gaussian reached minima in both directions; ORCA stopped at the 60-step limit in both. In both programs, the optimized ends have the bonds and energies of the reactant and product | Gaussian 28 min, ORCA 2 h 3 min |
| Single points and free-energy table (`thermo.py`) | ΔG‡ 39.30 (Gaussian) and 39.41 (ORCA), ΔG 10.89 and 11.00 kcal/mol (298.15 K, 1 M, reactant as the Boltzmann average of four conformers). Within 5×10⁻⁷ hartree of the printed values | Within 2 min each |
| Synchronicity (`rxncoord.py sync`) | At the TS, breaking 0.63 and forming 0.45 (Gaussian), 0.60 and 0.46 (ORCA): a concerted TS in which breaking runs ahead | — |
| Analysis (`elec.py summary`, `table`, `nbo`) | Charges, bond orders, orbital energies, dipole moment, NBO second-order perturbation energies (Gaussian), HOMO, LUMO, and electron density cubes (ORCA) | Within 1 min each |
| Energy diagram (`pdb2reaction energy-diagram`) | ΔG diagrams for both programs | — |

Findings from the test:

- The conformer ranking changed with the level of theory: c001 < c002 < c003 < c004 with xTB, c004 < c001 < c003 < c002 in DFT ΔG (spread 0.6 kcal/mol). The reactant at the IRC end was not the lowest conformer; it lay 1.2–1.3 kcal/mol above the conformer average.
- Without `recorrect=never`, the Gaussian IRC aborted partway through the first direction ([gaussian.md](gaussian.md)).
- With the same conformer (the reactant at the IRC end) as the reference, ΔG‡ was 38.4 kcal/mol with the MLIP (UMA, gas phase) and 38.1 kcal/mol with DFT (both programs).
- The two programs differed by 0.1 kcal/mol in both ΔG‡ and ΔG.
- No conformer search was run on the product (ΔG is for the conformer at the IRC end).
