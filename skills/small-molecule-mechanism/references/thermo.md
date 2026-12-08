# Free energies, solvation, energy diagrams, and kinetics

Build the tables with `scripts/thermo.py`. ORCA defaults to quasi-RRHO and Gaussian to the harmonic oscillator, so do not tabulate the Gibbs energies the programs print; recompute them with one formula.

## Free-energy formula

G = E + Gcorr

- E: the energy of the higher-level single point (6-311++G(d,p) by default).
- Gcorr: the thermal correction to G (zero-point energy, thermal energy, and −TS) from a frequency run at the geometry level.
- Solvation: the default is (c) below, with geometry optimization, frequencies, and single points all in SMD. Use (a) or (b) when the project has chosen them or to estimate how much the solvent treatment matters.

| Scheme | What goes into E | Columns of STATES.tsv |
|---|---|---|
| (c) Optimize in solution (default) | E(SMD, higher level // geometry in solution); Gcorr also from frequencies in solution | `name  freq_smd.out  sp_smd.out` |
| (a) Single point in solution + gas-phase thermal correction | E(SMD, higher level // gas-phase geometry) | `name  freq.out  sp_smd.out` |
| (b) Gas-phase single point + solvation free energy | E(gas, higher level) + [E(SMD) − E(gas)] (a difference at one level) | `name  freq.out  sp_gas.out  solv_gas.out  solv_smd.out` |

- The SMD energy (ORCA's `FINAL SINGLE POINT ENERGY`, Gaussian's `SCF Done`) includes both the electrostatic and the nonelectrostatic (CDS) terms (checked in the outputs of both programs).
- The error of SMD is about 0.6–1.0 kcal/mol for neutral molecules and about 4 kcal/mol on average for ions. A continuum solvent does not represent specific interactions in the first solvation shell (hydrogen bonds, proton relays) directly (Marenich, Cramer, Truhlar 2009; DOI 10.1021/jp810292n). For steps that involve hydrogen bonds or proton relays, also compare a model with explicit solvent molecules.
- In a model with explicit solvent molecules, count the added molecules on the reactant side as well (atom balance; `thermo.py` prints `ATOMS DIFFER` or `CHARGE DIFFERS` for a state whose atoms or charge do not match the reference state).

## Using thermo.py

```bash
cat > states.tsv <<'EOF'
# name   freq_output      sp_output
r_c1     r_c1_opt.out     r_c1_sp.out
r_c2     r_c2_opt.out     r_c2_sp.out
ts_c1    ts_c1_ts.out     ts_c1_sp.out
p        p_opt.out        p_sp.out
EOF
python $S/thermo.py states.tsv --temp 298.15 --conc 1 \
    --state "R=r_c1|r_c2" --state "TS=ts_c1" --state "P=p" \
    --ref R --barrier TS:R -o table.tsv
```

- The first table lists, for each species, E, zero-point energy, Hcorr, Gcorr, G, the number of imaginary modes, the lowest frequency, and the symmetry number. The `check` column is the difference (hartree) between G recomputed in the program's own convention and the G the program printed. If its magnitude exceeds 5×10⁻⁶ hartree, a warning appears (check the symmetry number, the linear-molecule detection, and how the frequencies were read).
- The second table gives ΔE, Δ(E+ZPE), ΔH, and ΔG (kcal/mol) for each state. `a+b` is a sum (two separated molecules); `a|b` is a Boltzmann ensemble of conformers (G = −RT ln Σ exp(−Gᵢ/RT); E and H are weighted averages).
- The `n_imag` column shows minima with imaginary modes and TSs without exactly one. Fix them before using the table.

### Settings

| Setting | Default | Meaning |
|---|---|---|
| `--temp` | Temperature of the frequency run | The experimental temperature; the frequencies need not be rerun |
| `--conc` | None (ideal gas at 1 atm) | Concentration of the standard state (mol/L). Use `--conc 1` for reactions in solution. The 1 atm → 1 M conversion is +1.89 kcal/mol per molecule at 298.15 K and matters only for steps that change the number of molecules (association, dissociation) |
| `--cut` | 100 | quasi-RRHO cutoff frequency (cm⁻¹); 0 gives the harmonic oscillator |
| `sigma=N` (per row) | Program's value | Rotational symmetry number. Set it when a run without symmetry, or a slightly distorted structure, gives 1 |
| `conc=M` (per row) | `--conc` | Concentration of that species alone (when the solvent itself is a reactant; 55.3 for water) |

quasi-RRHO switches the entropy of low-frequency vibrations smoothly to that of a free rotor (Grimme 2012; DOI 10.1002/chem.201200497). The enthalpy is left as is (as in ORCA). Imaginary modes are excluded from the sums. For the average moment of inertia of the free rotor, the value of the original paper (10⁻⁴⁴ kg m²) is used for both programs (ORCA itself uses a per-molecule average, so for molecules with low-frequency modes the printed ORCA value differs by about 10⁻⁵ hartree; the `check` column compares with a value recomputed in ORCA's own convention).

### What has been checked

For HCN, HNC, their TS, and the water dimer (lowest mode 20.6 cm⁻¹ in ORCA), the printed values of Gaussian (harmonic oscillator) and ORCA (quasi-RRHO) were reproduced within 5×10⁻⁷ hartree. Values at another temperature agreed with Gaussian's `temperature=353.15` and ORCA's `%freq Temp`.

## Selectivity (Curtin–Hammett)

When two products form from conformers or intermediates that interconvert quickly, compare the free energies of the TS ensembles that lead to each product.

```bash
python $S/thermo.py states.tsv --conc 1 --state "R=r_c1|r_c2" \
    --state "TS_A=tsA_c1|tsA_c2" --state "TS_B=tsB_c1" --ref TS_A
```

The product ratio is exp(−ΔΔG‡/RT). At 298 K, 1.36 kcal/mol corresponds to a factor of 10, so state any difference below 2 kcal/mol alongside the range from "Error estimates".

## Rate constants

`--barrier TS:R` gives the Eyring rate k = (k_B T/h) exp(−ΔG‡/RT). For a bimolecular step, the unit is (mol/L)⁻¹ s⁻¹ when `--conc 1` is given. For H transfers it also gives the value multiplied by the Wigner factor κ = 1 + (hν‡/k_B T)²/24. The Wigner factor is a rough approximation; for H transfers with large imaginary frequencies (above 1000 cm⁻¹), do not base a conclusion on the factor itself. Obtain kinetic isotope effects from the difference of ΔG‡ between frequency runs with H and with D (Gaussian `freq=(readfc,readisotopes)`, ORCA masses in `%coords`; neither has been run).

## Energy diagrams

```bash
pdb2reaction energy-diagram -i "[0.0, 31.2, -15.4]" \
    --label-x R --label-x TS --label-x P --label-y 'ΔG (kcal/mol)' -o diagram.png
```

- State the reference (the state set to 0), the level of theory, the solvent, the temperature, and the standard state in the caption.
- For a catalytic cycle, name the rate-determining states by the TS–intermediate pair with the largest δE (the energetic span), not by the highest TS and the lowest intermediate. δE = G(TS) − G(intermediate) if the TS comes after the intermediate; if it comes before, add the ΔG of the reaction (Kozuch, Shaik 2011; DOI 10.1021/ar1000956).

## Error estimates

When a conclusion (which mechanism is favored, a selectivity) rests on differences of a few kcal/mol, compare the following to get a range. The user decides which to compare.

| What changes | How |
|---|---|
| Functional | Single points with another functional at the same geometries (`qcinput.py … sp --method <functional>`) |
| Basis set | Change the single-point basis (`--sp-basis def2-TZVPP`, for example) |
| High-accuracy functional | ωB97M-V/def2-TZVPP//ωB97M-V/def2-SVP in ORCA ("Higher accuracy" in [orca.md](orca.md)) |
| Electron correlation | DLPNO-CCSD(T) single points in ORCA ([orca.md](orca.md)) |
| Solvent treatment | (a), (b), and (c) above; explicit solvent molecules |
| Conformers | Widen the energy window kept and recompute |
| BSSE of complexes | Counterpoise ([gaussian.md](gaussian.md)) |
