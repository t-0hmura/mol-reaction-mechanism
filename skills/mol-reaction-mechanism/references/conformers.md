# Conformer search (CREST, xtb)

The examples use CREST 3.0.2 and xtb 6.7.1. Run conformer searches as CPU jobs, with the two lines below in the job script.

```bash
export OMP_NUM_THREADS=8 OMP_STACKSIZE=2G OPENBLAS_NUM_THREADS=1
crest r.xyz -gfn2 -alpb toluene -chrg 0 -uhf 0 -T 8 > crest.out 2>&1
```

- `-uhf` is the number of α minus β electrons (spin multiplicity − 1). `-alpb` is the xTB continuum solvent, a different model from the SMD of the DFT stage.
- Outputs: `crest_conformers.xyz` (conformers, lowest energy first; the second line of each structure holds its total energy), `crest_best.xyz`, and `crest.energies` (relative energies in kcal/mol).
- Check for `CREST terminated normally.` at the end.
- Always set `OPENBLAS_NUM_THREADS=1`. Without it, the line `OpenBLAS Warning : Detect OpenMP Loop and this application may hang.` is written to the output over and over (580,000 lines in 25 seconds for a GFN2-xTB search on 20 atoms).

## Reactants, products, and intermediates

Run one search per state. Start from a structure whose charge, protonation state, and stereochemistry are already fixed (CREST searches without changing configuration or bonds). Treat tautomers and protonation states as separate states, each with its own search (`-tautomerize` and `-protonate` have not been run).

## Complexes (the pre-reaction complex of a bimolecular reaction)

Place the two molecules close by hand and search with `-nci` (a wall potential keeps the molecules from drifting apart).

```bash
crest complex.xyz -nci -gfn2 -alpb water -chrg 0 -uhf 0 -T 8 > crest.out 2>&1
```

Do not use `xtb dock A.xyz B.xyz`: the conda build of xtb 6.7.1 aborted in the final optimization with `stack smashing detected` (HCN and water, 2026-12-04).

## Pruning

```bash
crest r.xyz -cregen crest_conformers.xyz -ewin 3         # re-sort with a narrower window (crest_ensemble.xyz)
python $S/qcout.py split crest_conformers.xyz --prefix r_c --ewin 3 --max 10
```

1. Narrow the candidates by the xTB energy window (the CREST search default is 6 kcal/mol).
2. Reoptimize the remaining conformers with the MLIP (`pdb2reaction opt -i r_c_001.xyz -q 0 -m 1 -b uma -o opt_r_c_001`), merge those that converge to the same structure, and rank them again. To rank by free energy, run frequencies on the optimized structures (`pdb2reaction freq -i opt_r_c_001/final_geometry.xyz -q 0 -m 1 -b uma --out-json -o freq_r_c_001`; the value is `thermochemistry.sum_EE_and_thermal_free_energy_ha` in `result.json`, the number of imaginary modes `n_imaginary`).
3. Pass the top conformers to DFT.

The window and number to keep can change the conclusion, so follow the project's decision; if there is none, ask the user. xTB and DFT can rank conformers differently, so do not pass only the lowest xTB conformer to DFT.

## TS conformers

There are two routes. When many rotatable bonds surround the reacting part, use both.

1. Compute a path from each reactant conformer: from each pruned reactant conformer, find the TS with pdb2reaction Scan-list mode, or with Endpoint mode and the matching product conformer ([mlip.md](mlip.md)).
2. Search conformers of the TS structure with the reacting atoms held: start from the MLIP TS.

```bash
crest ts.xyz -constrain 3,4,11,14      # indices of the reacting atoms (from rxncoord.py bonds); writes the template .xcontrol.sample and coord.ref
mv .xcontrol.sample cinp
crest ts.xyz -cinp cinp -gfn2 -alpb toluene -chrg 0 -uhf 0 -T 8 > crest.out 2>&1
```

The template holds the given atoms at the reference structure (`atoms:`, `force constant=0.5`, and `reference=coord.ref` under `$constrain`) and searches with the other atoms (`atoms:` under `$metadyn`). A distance can be given directly (`distance: 2, 3, 1.90`), but the potential is harmonic and the distance drifts from the target (1.80 Å for a C–C of n-butane set to 1.90 Å). The conformers found are TS guesses, not TSs: put each through pdb2reaction TS-only mode or a DFT TS optimization, and check the imaginary mode and the IRC.

A TS from a scan or Endpoint mode is not necessarily the lowest conformer. For the Claisen rearrangement of chorismate (dianion, in water), the scan gave a boat TS, and the search with the four atoms of the forming and breaking bonds held found the chair (five conformers; the chair TS is 2.6 kcal/mol below the scan TS in MLIP free energy). Take the barrier from the lowest reactant conformer and the lowest TS conformer.

## What has been checked

The search, the restrained search, and `-cregen` were run on n-butane (force field), and `-nci` on the HCN–water complex (GFN2-xTB, ALPB) (2026-12-04). For chorismate (24 atoms, dianion, ALPB water), 40 reactant conformers were optimized with the MLIP and run through frequencies, and five TS conformers through TS-only mode (2026-12-05).
