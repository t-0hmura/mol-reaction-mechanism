# The DFT stage in ORCA 6.1.1

Write inputs with `scripts/qcinput.py orca <JOB> …`. This page gives the input of each JOB, the output lines that tell success, and what has been run. The checks used HCN ⇌ HNC, the water dimer, and H₂ (2026-12-04, ORCA 6.1.1). The input formats were checked with ωB97M-V and def2 basis sets, and HCN ⇌ HNC was run in SMD(water) at the default level.

## Running ORCA

```bash
export PRTE_MCA_rmaps_default_mapping_policy=':oversubscribe'
/path/to/orca x.inp > x.out
```

- Call `orca` by its absolute path (parallel runs need it).
- The number of processes comes from `%pal nprocs N end` and the memory from `%maxcore` (MB per core) in the input; `qcinput.py` writes them from `--nproc` and `--mem` (total GB). Match them to the job's CPU and memory request.
- When ORCA runs inside a multi-node PBS job, `mpirun` reads the PBS node list, tries to ssh to the other nodes, and stops with `Permission denied`. In the shell that starts ORCA, unset the PBS variables first (`for v in $(compgen -v PBS_); do unset "$v"; done`).
- Do not run two inputs of the same name in the same directory at once (they share `x.gbw`, `x.hess`, and so on). Keep `x.gbw` (wavefunction), `x.hess` (Hessian), and `x.xyz` (optimized geometry); later steps use them.

## Level of theory

The default is M06-2X/6-31G(d,p) for geometries and frequencies and 6-311++G(d,p) for single points, with every step in SMD (`--solvent`). Use `--method M06` for systems with a metal. `TightSCF` and the integration grid `DEFGRID3` are added (change the grid with `--grid`). For hybrid functionals, RIJCOSX and the auxiliary basis def2/J are added automatically. M06-2X runs with an analytic Hessian in SMD too (frequencies and the initial TS Hessian).

- ORCA's 6-31G(d,p) goes up to Zn; for Br it stops with `There are no main basis functions on atom number N (Br)` (6-311++G(d,p) does cover Br). Run systems with Br in Gaussian, or let the project choose the geometry basis.
- ORCA uses five spherical d functions, while Gaussian uses six Cartesian d functions (6D) for 6-31G(d,p), so the total energies of the two programs differ even for the same structure.
- Give a basis set to one element with `--elem-basis Zn=def2-TZVP` (writes `NewGTO Zn "def2-TZVP" end` in `%basis`). In ORCA, `SDD` names only an ECP; given as a basis set it stops with `Pure ECPs not allowed in GTO definition`, so `qcinput.py` refuses SDD for ORCA. Run systems with SDD in Gaussian.

### Higher accuracy (ωB97M-V)

For higher accuracy, use ωB97M-V/def2-TZVPP//ωB97M-V/def2-SVP. In a benchmark of about 5000 data points, ωB97M-V had a smaller overall error than 11 other functionals, including M06-2X and ωB97X-D (Mardirossian, Head-Gordon, *J. Chem. Phys.* **2016**, *144*, 214110; DOI 10.1063/1.4952647). Add these three options to every step:

```bash
python $S/qcinput.py orca opt r.xyz -q 0 -m 1 --solvent toluene --method wB97M-V --basis def2-SVP --sp-basis def2-TZVPP --name r_opt
```

- ORCA 6.1.1 has no analytic Hessian for the nonlocal VV10 dispersion (the "-V" of ωB97M-V). `! wB97M-V … Freq` stops with "DFT-NL dispersion correction analytic Hessian not yet implemented: Please use !NUMFREQ instead!". When the functional name ends in `-V` or `-NL`, `qcinput.py` writes `NumFreq` for frequencies and `NumHess true` for the initial TS Hessian. A numerical frequency run takes six gradient calculations per atom (fewer for linear molecules).
- With `--sp-basis def2-TZVPD`, the single points are ωB97M-V/def2-TZVPD, the level of the OMol25 data set on which UMA was trained.
- `wB97M-D3BJ` and `wB97M-D4` run with an analytic Hessian (`Opt Freq` on HCN took about half the time of `Opt NumFreq` with ωB97M-V under the same conditions). Whether to use them for geometries and frequencies is the project's decision.

## Input and pass criteria for each JOB

| JOB | Input (default level, `--solvent toluene`) | Lines that tell success |
|---|---|---|
| `opt` | `! M062X 6-31G(d,p) Opt Freq TightSCF DEFGRID3 SMD(toluene)` | `THE OPTIMIZATION HAS CONVERGED`; no `***imaginary mode***` under `VIBRATIONAL FREQUENCIES`; `ORCA TERMINATED NORMALLY` |
| `ts` | `! … OptTS Freq …` with `%geom Calc_Hess true end` | One imaginary mode in the last `VIBRATIONAL FREQUENCIES` (the output also lists the frequencies of the Hessian at the first structure, so read the last table) |
| `irc` | `! … IRC …` with `%irc MaxIter N InitHess Read Hess_Filename "ts.hess" end` | "Reading the IRC" below |
| `sp` | `! M062X 6-311++G(d,p) TightSCF DEFGRID3 SMD(toluene)` | `FINAL SINGLE POINT ENERGY` (equal to `Total Energy after SMD CDS correction`, so it includes the nonelectrostatic CDS term) |
| `stab` | `! UKS …` with `%scf STABPerform true STABRestartUHFifUnstable true end` | `The stability analysis shows that the wavefunction is stable`. If unstable, the output says `… indicates that the wavefunction is unstable`, and ORCA rebuilds the orbitals and converges again |
| `analysis` | `! M062X 6-31G(d,p) … Hirshfeld` with `%plots` (HOMO, LUMO, and electron density cubes; spin density for open shells) | `HIRSHFELD ANALYSIS`, `MAYER POPULATION ANALYSIS`, `<name>_homo.cube`, and so on |
| `fukui` | Three inputs, neutral, anion, and cation (6-311++G(d,p), `Hirshfeld`, same geometry) | `elec.py fukui` |

- `qcout.py check x.out` puts normal termination, energy, number of imaginary modes, ⟨S²⟩, stability, and solvent on one line.
- An optimization that reaches the iteration limit without converging still ends with `ORCA TERMINATED NORMALLY` (the frequency run that follows does not start). For `OptTS`, only the frequencies of the Hessian at the first structure remain, so judge convergence by `THE OPTIMIZATION HAS CONVERGED`. `qcout.py check` sets `normal_end` to `NO` in this case and adds a note.
- In `qcinput.py`, `ts --recalc N` adds `Recalc_Hess N` to `%geom` (recompute the Hessian every N cycles), and `--maxcycles N` for `opt` and `ts` adds `MaxIter N`.
- With ωB97M-V (VV10), `opt` becomes `Opt NumFreq`, `ts` becomes `OptTS NumFreq` with `Calc_Hess true NumHess true`, and `irc` without `--hess` becomes `InitHess calc_numfreq`. `Opt NumFreq` in SMD also runs.
- To read the initial TS Hessian from another calculation, use `ts --hess guess.hess` (`%geom InHess Read InHessName "guess.hess" end`). Passing a `.hess` from another level has not been run.

### Reading the IRC

Pass the `ts.hess` written by the TS frequency run with `--hess` (the Hessian is not recomputed; the output says `...good, the file ts.hess exists`). `--points` is the maximum number of steps in each direction. The run writes these files:

| File | Content |
|---|---|
| `<name>_IRC_F_trj.xyz`, `<name>_IRC_B_trj.xyz` | Forward and backward trajectories (from the point next to the TS to the end; the comment line of each point holds its energy) |
| `<name>_IRC_Full_trj.xyz` | The whole trajectory (backward end → TS → forward end) |
| `<name>_IRC_F.xyz`, `<name>_IRC_B.xyz` | The last forward and backward points (pass them to `opt` for the two ends) |

For each direction, the output prints a table of step, energy, difference from the TS (kcal/mol), and gradient; `IRC PATH SUMMARY` at the end gives the whole table (in the order of `_IRC_Full_trj.xyz`, with `<= TS` on the TS row). A direction that converged ends with `THE IRC HAS CONVERGED`. A direction that prints `MAXIMUM NUMBER OF ITERATIONS REACHED - STOPPING IRC RUN` stopped at the `--points` limit. The run still ends normally, so read the note column of `qcout.py check` (`IRC stopped at the step limit`), and either rerun with more `--points` or check the connection by optimizing that end. `qcout.py split <name>_IRC_Full_trj.xyz --prefix irc` writes one XYZ per point and prints the relative energies. Decide which direction is the reactant side by its bonds, not by whether it is forward or backward. An IRC stops short of the minima, so optimize both ends with `opt` before comparing them with the reactant and product (`pdb2reaction bond-summary -i <optimized end>.xyz r.xyz` shows no bond change).

### Open-shell character

Run `stab` on structures that may be singlet biradicals (TSs with strongly stretched bonds, homolysis) and on transition metals. For H₂ stretched to 2.0 Å, an instability was found, and the reconverged solution had ⟨S²⟩ = 0.72. For a structure reported as unstable, redo the optimization and frequencies with an unrestricted solution (`--method "UKS M062X"`) and report `Expectation value of <S**2>`. When the order of spin states matters, optimize each multiplicity with its own `-m` and compare single points at one level.

### Another temperature

Do not rerun the frequencies. `thermo.py --temp 353.15` computes the values from the same frequencies (they agreed with the 353.15 K values from ORCA's `! … PrintThermoChem` with `%geom InHessName "x.hess" end` and `%freq Temp 298.15, 353.15 end`).

## Thermochemistry

- ORCA's Gibbs energy (`Final Gibbs free energy`) uses quasi-RRHO (100 cm⁻¹) by default, with the molecule's average moment of inertia for the free rotor. `thermo.py` uses the value of Grimme's original paper (10⁻⁴⁴ kg m²) for both programs, so for molecules with low-frequency modes it differs slightly from ORCA's printed value (7×10⁻⁶ hartree for the water dimer, lowest mode 20.6 cm⁻¹). The `check` column of `thermo.py` compares with a value recomputed in ORCA's own convention and does not include this difference.
- Atomic masses are average atomic weights (Gaussian uses the most abundant isotope).
- The symmetry number comes from the point group (`Point Group: …, Symmetry Number: …`). The output also has a table of rotational entropies for symmetry numbers 1–12.

## Higher-level check (DLPNO-CCSD(T))

```
! DLPNO-CCSD(T) def2-TZVPP def2-TZVPP/C TightSCF
%maxcore 2000
* xyzfile 0 1 x.xyz
```

`E(CCSD(T))` becomes the `FINAL SINGLE POINT ENERGY`. Read the `T1 diagnostic` too (0.014 for HCN). PNO settings (`TightPNO` and so on) and basis-set extrapolation have not been run. `qcinput.py` does not write this input (edit the first line of an `sp` input).

## Cube files

The `%plots` block of `analysis` writes `<name>_homo.cube`, `_lumo.cube`, and `_dens.cube` (80³ points) during the run. Make the electrostatic potential after the run with `orca_plot` (`x.gbw`, `x.densities`, and `x.densitiesinfo` must be in the same directory).

```bash
printf '1\n43\nx.scfp\n4\n80\n11\n12\n' | /path/to/orca_plot x.gbw -i     # x.scfp.esp.cube
```

The standard input selects, in order: plot type (1) → electrostatic potential (43) → density name (`x.scfp`) → grid points (4 → 80) → generate (11) → exit (12).

## Charges, bond orders, and localized orbitals

- `! Hirshfeld`, `! MBIS`, and `! CHELPG` print the respective charges. Mayer bond orders are printed by default (0.1 and above). They depend on the basis set (C≡N of HCN: 3.00 with 6-31G(d,p), 2.69 with 6-311++G(d,p)), so `analysis` uses the geometry basis.
- `! NBO` needs an external NBO program. Without it, ORCA prints "Environment variable NBOEXE for nbo6.exe or nbo5.exe not set! Skipping NBO-Analysis", skips the analysis, and ends normally. Run NBO in Gaussian ([gaussian.md](gaussian.md)).
- `%loc LocMet IAOIBO end` gives IBO localized orbitals ([analysis.md](analysis.md)).

## Solvent names

Names accepted in `SMD(<name>)`: water, toluene, benzene, acetonitrile, methanol, ethanol, chloroform, dichloromethane, thf, dmso, dmf, acetone, diethylether, n-hexane, 1,4-dioxane (the same 15 as in Gaussian).

## Untested features

`%geom Scan` (bond scans) and `Constraints`, NEB-TS, counterpoise (ghost atoms), spin density cubes, heavy elements that need ECPs, open-shell transition metals, and `%pal` with 8 or more cores (the tests ran on 1 core). Run one input and read its output before relying on any of these.
