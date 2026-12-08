---
name: small-molecule-mechanism
description: "Computational study of reaction mechanisms of small molecules (organic molecules, organocatalysts, small complexes; no cluster cut): reaction coordinate and order hypotheses, CREST/xtb conformer search, MLIP paths and TS candidates with pdb2reaction, DFT geometries, frequencies and IRC in ORCA 6, Gaussian 16 or pdb2reaction -b dft, SMD single points, Gibbs energy tables, energy diagrams, and charge, bond-order, NBO, orbital, Fukui and distortion/interaction analysis. Bundled scripts write ORCA and Gaussian inputs, judge the outputs, project the TS imaginary mode onto the reacting bonds, and build free-energy tables. TRIGGER when writing ORCA or Gaussian inputs for a mechanism, judging an optimization, TS or IRC, checking that a TS imaginary mode moves the forming and breaking bonds, calling a step concerted, stepwise or asynchronous, or computing ΔG‡, selectivity or rate constants. SKIP for enzyme active-site cluster models and for writing job scripts."
---

# Reaction mechanisms of small molecules (conformer search → MLIP → DFT)

A conformer search widens the set of candidate structures, the MLIP narrows the paths and TS candidates at low cost, and DFT confirms them. Report structures, energies, and analyses from the DFT results. A level of theory, energy window, or threshold fixed by the project takes precedence over the defaults here; for anything the project has not fixed, ask the user instead of choosing.

## Workflow

| Stage | Content | Tools | Details |
|---|---|---|---|
| 0 Preparation | Reaction, experimental conditions, mechanism hypotheses, level of theory | — | "Preparation" below |
| 0 Reaction coordinate | Forming and breaking bonds, order hypotheses, candidate reactive sites, scan specification | `scripts/rxncoord.py` | [reaction-coordinate.md](references/reaction-coordinate.md) |
| 1 Conformer search | Conformers of reactants, products, intermediates, and complexes; pruning; TS conformers | CREST, xtb | [conformers.md](references/conformers.md) |
| 2 MLIP | Paths and TS candidates, connectivity by IRC, candidates for DFT | pdb2reaction | [mlip.md](references/mlip.md) |
| 3 DFT | Optimization and frequencies, TS, IRC, wavefunction checks, single points, SMD | ORCA 6.1.1, Gaussian 16, pdb2reaction (`-b dft`) | [orca.md](references/orca.md), [gaussian.md](references/gaussian.md), [pdb2reaction-dft.md](references/pdb2reaction-dft.md) |
| 4 Free energy | Thermal corrections, conformer averages, energy diagrams, rate constants, error estimates | `scripts/thermo.py` | [thermo.md](references/thermo.md) |
| 5 Analysis | Charges, bond orders, NBO, orbitals, Fukui functions, distortion/interaction | `scripts/elec.py` | [analysis.md](references/analysis.md) |
| 6 Report | Tables, coordinates, figures, checklist | — | "Report" below |

[coverage.md](references/coverage.md) lists which procedures have been run and checked. Run any input marked "not run" once and read its output before relying on it.

## Preparation

Write down the following before any calculation. Do not fill a blank by guessing; ask the user.

1. The reaction: structures of reactants, products, catalysts, and additives; total charge; spin multiplicity; protonation states and tautomers; stereochemistry.
2. Experimental conditions and the quantities to compare: solvent, temperature, concentration, and observables (rate constants, yields, selectivity, isotope effects).
3. Mechanism hypotheses: concerted or stepwise, ionic or radical, the elementary steps of a catalytic cycle, and whether solvent molecules or counterions are included explicitly. For each hypothesis, list the forming and breaking bonds by atom index ([reaction-coordinate.md](references/reaction-coordinate.md)).
4. Level of theory and composite scheme: "Level of theory" and "Decisions for the user" below.

Order the atoms in the reactant and product XYZ files identically. The MLIP stage and the comparison of charges and bond orders need this.

## Level of theory

The default for both ORCA and Gaussian is M06-2X/6-311++G(d,p)//M06-2X/6-31G(d,p): geometries and frequencies with 6-31G(d,p), energies from 6-311++G(d,p) single points. Geometry optimizations, frequencies, and single points all run in SMD. Pass a level chosen by the project with `--method`, `--basis`, and `--sp-basis`.

- Give the same `--solvent <name>` to every step. Drop `--solvent` only for gas-phase reactions.
- Use M06 for systems with a metal (`--method M06`). The project decides the basis set and ECP for the metal. To give a metal its own basis, pass `--elem-basis Zn=SDD` to every step (Gaussian adds the SDD ECP; ORCA has no basis set called SDD, so run systems with SDD in Gaussian). The SMD radius of a metal differs between programs (Zn: 1.39 Å in Gaussian, 2.10 Å in ORCA; the energy of bare Zn²⁺ in water differs by 0.26 hartree), so run a reaction with a metal in one program from start to end.
- For higher accuracy, use ωB97M-V/def2-TZVPP//ωB97M-V/def2-SVP in ORCA (`--method wB97M-V --basis def2-SVP --sp-basis def2-TZVPP`). ORCA 6.1.1 has no analytic Hessian for ωB97M-V, so frequencies and the initial TS Hessian are numerical (`qcinput.py` writes `NumFreq`) and cost six gradient calculations per atom. Gaussian 16 has no ωB97M-V (see "Higher accuracy" in [orca.md](references/orca.md)).
- pdb2reaction can run the DFT stage as well (`-b dft`, PySCF or GPU4PySCF), on GPU and with analytic DFT Hessians. It has no NBO or Fukui analysis and no per-element basis sets such as SDD on a metal ([pdb2reaction-dft.md](references/pdb2reaction-dft.md)).
- Put results from one program at one level into each energy diagram or table (`thermo.py` warns when programs are mixed).

## Decisions for the user

If the project has not fixed these, ask the user before going on.

- A level other than the default (functional, basis set, dispersion correction), or an additional high-accuracy calculation (ωB97M-V in ORCA); the basis set and ECP for metals.
- A solvation scheme other than the default ((a) and (b) in [thermo.md](references/thermo.md)), or explicit solvent molecules.
- The energy window and number of conformers to keep, and the window of MLIP candidates passed to DFT.
- What to compare in the error estimate (functional, basis set, DLPNO-CCSD(T), solvent treatment).

## Running the DFT stage

The scripts use only the Python standard library. The commands in the references use `$S` for the scripts directory.

```bash
S=/path/to/small-molecule-mechanism/scripts

# 1. Write inputs (opt for R and P, ts for the TS; the same solvent at every step)
python $S/qcinput.py orca opt r.xyz  -q 0 -m 1 --solvent toluene --nproc 8 --mem 16 --name r_opt
python $S/qcinput.py orca ts  ts.xyz -q 0 -m 1 --solvent toluene --nproc 8 --mem 16 --name ts_opt
# 2. Run them with ORCA or Gaussian (usually as cluster jobs)
# 3. Judge the outputs (normal termination, number of imaginary modes, <S^2>, wavefunction stability)
#    and check that the imaginary mode moves the reacting bonds
python $S/qcout.py check r_opt.out ts_opt.out
python $S/rxncoord.py mode ts_opt.out --rp r.xyz p.xyz
# 4. IRC (reads the Hessian of the TS frequency run) -> optimize both ends -> compare bonds with R and P
python $S/qcinput.py orca irc ts_opt.xyz -q 0 -m 1 --solvent toluene --hess ts_opt.hess --name ts_irc
pdb2reaction bond-summary -i irc_end_r_opt.xyz r_opt.xyz
# 5. Single point with the larger basis
python $S/qcinput.py orca sp r_opt.xyz -q 0 -m 1 --solvent toluene --name r_sp
# 6. Free-energy table
python $S/thermo.py states.tsv --conc 1 --state "R=r" --state "TS=ts" --state "P=p" --ref R --barrier TS:R -o table.tsv
# 7. Analysis
python $S/qcinput.py orca analysis ts_opt.xyz -q 0 -m 1 --solvent toluene --name ts_ana
python $S/elec.py summary ts_ana.out
```

For Gaussian, replace `orca` with `g16` (inputs are `.gjf`, outputs `.log`; extract an optimized geometry with `qcout.py xyz x.log -o x.xyz`). JOB is one of `opt`, `ts`, `irc`, `sp`, `analysis`, `stab`, and `fukui`; options are in `qcinput.py -h`. Commands and pass criteria for the pdb2reaction DFT are in [pdb2reaction-dft.md](references/pdb2reaction-dft.md).

## Pass criteria

| Stage | Passes when |
|---|---|
| Conformer search | `CREST terminated normally.`; the energy window and number kept are recorded |
| MLIP | `scientific_status: success` and `connectivity_validated: true` in `summary.json`; the imaginary mode moves the reacting bonds |
| DFT minimum | Normal termination; no imaginary mode (`n_imag` of `qcout.py check`) |
| DFT TS | One imaginary mode that moves the forming and breaking bonds (every `as_expected` of `rxncoord.py mode` is `yes`) |
| IRC | Both ends, once optimized, have the bonds of the intended reactant and product (`bond-summary` shows no change) |
| Wavefunction | Run a stability analysis (`stab`) on TSs with strongly stretched bonds, radicals, and metals; if unstable, redo with an unrestricted solution |
| Single point | Normal termination; the same charge, multiplicity, and solvent as the optimization |
| Table | No warning in the `check` column of `thermo.py`; atoms and charge balance against the reference state |

If a small imaginary mode (tens of cm⁻¹) remains at a minimum, use a finer integration grid, or displace the structure along the mode and optimize again. Do not put a structure with a leftover imaginary mode into a table.

A DFT TS optimization started from an MLIP TS often fails to converge (10 of 31 Gaussian runs in the 11-reaction test). How to tell whether it has left the TS region, when to stop it, and what to rerun with are in "When a TS optimization does not converge" and "Minima on a flat surface" in [gaussian.md](references/gaussian.md). A one-atom species (a Br atom, for example) has no vibrational frequencies, so skip the imaginary-mode check for it.

## Report

- Table: E, zero-point energy, H, and G for each state, the imaginary frequency, ΔG and ΔG‡ (the output of `thermo.py -o`). State the level of theory, the solvation model and scheme, the temperature, the standard state (1 atm or 1 M), the quasi-RRHO cutoff frequency, and the program and version.
- Coordinates: XYZ files of all structures and the location of inputs and outputs.
- Figures: energy diagram ([thermo.md](references/thermo.md)), TS structures with the forming and breaking bond lengths, orbitals and densities ([analysis.md](references/analysis.md)), and the mechanism scheme.
- Checklist: the number of imaginary modes of every structure, IRC connectivity, charge and multiplicity, one level of theory throughout, units (kcal/mol or kJ/mol), and MLIP values kept apart from DFT values.

Label MLIP barriers, DFT//MLIP values, and values from DFT-optimized structures so that they are not confused.

## Pitfalls

- If the atom order of the reactant and product differs, the MLIP path breaks. Build the product from the reactant XYZ.
- Do not pass only the lowest xTB conformer to DFT; the ranking changes.
- Do not tabulate the Gibbs energies the programs print. ORCA uses quasi-RRHO and Gaussian the harmonic oscillator by default, and they treat atomic masses differently. Recompute both with one formula in `thermo.py`.
- ΔG of a bimolecular step depends on the standard state. For reactions in solution, add `--conc 1`.
- Pass the same `--solvent` to optimization, frequencies, IRC, single points, and analysis. If one step lacks it, gas-phase and solution values mix (the note column of `qcout.py check` shows the solvent).
- ORCA's `! NBO` skips the analysis and still ends normally when no NBO program is installed. Run NBO in Gaussian.
- An IRC stops short of the minima. Optimize both ends before comparing them.
- The program takes the symmetry number from the point group. For a structure whose symmetry is broken, it is 1; set it with `sigma=N` in `states.tsv`.
- `qcinput.py` stops rather than overwrite an existing input of the same name. To rerun a failed step, move the old input and output to another name first.
