# Paths and TS candidates with an MLIP (pdb2reaction)

The [pdb2reaction documentation](https://t-0hmura.github.io/pdb2reaction/) is the reference for commands and outputs; this page covers only what small molecules need. The three input modes are in [`all`](https://t-0hmura.github.io/pdb2reaction/all.html), the checks of each result in [Tips for studying reaction mechanisms](https://t-0hmura.github.io/pdb2reaction/mechanism-tips.html), the commands in the [command reference](https://t-0hmura.github.io/pdb2reaction/reference/commands/index.html), and job scripts in the [HPC example](https://t-0hmura.github.io/pdb2reaction/hpc-example.html).

## Running small molecules

```bash
# From reactant and product (XYZ files with the same atom order)
pdb2reaction all -i r.xyz p.xyz -q 0 -m 1 -b uma --tsopt --thermo -o out_c1
# From the reactant and the atom pairs to bring together or pull apart (1-based indices, distances in Å)
pdb2reaction all -i r.xyz -q 0 -m 1 -b uma -s '[(3, 11, 1.60)]' --tsopt --thermo -o out_scan
# From a TS candidate
pdb2reaction all -i ts_guess.xyz -q 0 -m 1 -b uma --tsopt --thermo -o out_ts
```

- For small molecules, do not use `-c` (cluster extraction) or `-l` (per-residue charges); always give the total charge `-q` and the spin multiplicity `-m`.
- Reactant and product must list the same atoms in the same order. Build the product by moving the coordinates of the reactant XYZ (a separately drawn structure shuffles the order). CREST keeps the order, so run conformer searches after this mapping is made.
- Write the scanned pairs and target distances with `rxncoord.py bonds` ([reaction-coordinate.md](reaction-coordinate.md)).
- For a reaction with several stages, list one specification per stage after `-s` (`-s '[(3, 11, 1.60)]' '[(5, 20, 0.97)]'`). Each stage's scan starts from the end of the previous stage (the structure with the distances held). The path ends are the structures reoptimized without restraints.
- For a bimolecular reaction, use the complex ([conformers.md](conformers.md)) as the reactant. The free energy from the separated molecules is computed at the DFT stage (`a+b` in [thermo.md](thermo.md)).
- Run each conformer and each mechanism hypothesis in its own output directory.

## Pass criteria

`scientific_status: success` in `summary.json` covers convergence of the requested stages and the number of imaginary modes of the TS. Check three more points separately.

1. `post_segments[].endpoint_opt.connectivity_validated` is `true` (both optimized IRC ends have the same bonds as the path ends). `false` means the TS connects other states.
2. The imaginary mode moves the forming and breaking bonds and the transferred H (`segments/seg_NN/ts/vib/imag_*_trj.xyz`).
3. `segments/seg_NN/reactant.*` and `product.*` are the intended reactant and product (compare them with the inputs using `pdb2reaction bond-summary`; also check proton positions and stereochemistry).

When one reaction gives several segments, treat them as candidate steps of a stepwise mechanism and check the three points for each.

- A run started from a TS candidate (TS-only mode) has no path ends, so `connectivity_validated` (point 1) is not recorded; rely on point 3. Of the two IRC ends, the one higher in energy is named the reactant.
- A metal–ligand bond whose length lies near the bond threshold can appear and disappear in the list of bond changes. Read it apart from the bond changes of the intended step (in a carbonic anhydrase model, the Zn–O coordination switched at the TS of the attack on CO₂).

## When a stage does not come out

Symptoms seen in the 11-reaction test ([coverage.md](coverage.md)) and the fixes that worked.

| Symptom | Cause | Fix |
|---|---|---|
| Stops with `XTBError: xTB failed`, and the xtb output says `Self consistent charge iterator did not converge` | The SCC of the xTB solvent correction does not converge for an anion, a radical, or a charge-separated structure | Add `--solvent-xtb-cmd 'xtb --etemp 1000'` (raises the xTB electronic temperature; the remedy given in `pdb2reaction all --help-advanced`). With this, the aldol condensation, H abstraction from HBr, and the chymotrypsin model ran to the end |
| `scientific_status_reasons` contains `path:raw_seg_NNN:endpoint_hei` and that stage has no segment | (1) The end of the scan, optimized without restraints, returned to the starting side (the product of that stage is not a minimum). (2) The path only climbs and its highest point is at an end | Compare the driven distances in the last structure of `_work/scan/stage_NN/` and in the end optimized without restraints (`_work/path_opt/seg_NNN_init01_*/final_geometry.xyz`). For (1) with a following stage, add the reverting bond to the next stage's specification as well, so that it stays held. If a proton transfer happens without a barrier just before the next TS, read it together with the next stage as one step (the HheC model). For (2) there is no TS; report only the free energies of the two ends (ligand exchange in the carbonic anhydrase model) |
| A stage with several bond changes gives only one TS, or the same TS appears twice in opposite directions | TS optimization targets only the highest point of each segment. A shallow intermediate falls back to a neighboring state in the end optimization | Add `--refine-path`, and in the scan of the last stage specify every bond of the product (the ones to keep as well as those that form and break). The path then splits at each bond change and each segment gets its own TS. In the chymotrypsin model, the two steps reported in the paper split into four TSs |
| The proton acceptor is far away (4–6 Å in the cases seen), and the scan breaks another bond or the TS optimization does not converge | The path mixes in a reorientation | Before the transfer stage, add a stage that turns the donor H toward the acceptor (distance down to 1.8 Å, no bond change). Do not count its segment as a reaction step. If a shallow intermediate reverts during the reorientation, use the `--refine-path` route above |
| TS optimization converges to a point with two or more imaginary modes (`saddle_validation: higher_order`) | A flat surface | Add `--flatten`. For a step with a barrier of about 1 kcal/mol, neither `--flatten` nor its combination with fp64 post-processing (`--precision-post fp64`) may give a first-order saddle point (the deprotonation in the BezA model). Record that step as "no TS from the MLIP" and check it at the DFT stage (for this BezA step, the DFT TS optimization also moved to the reactant side within 5 steps and did not converge) |
| The TS optimization converged, but both IRC ends have the same bonds | A saddle point of another motion (approach or rotation of the molecules) | It is not the TS of that step; revise the scan specification |

## Choosing candidates for DFT

- For each hypothesis and conformer, tabulate the barrier after TS optimization (`post_segments[].mlip.barrier_kcal`, or `gibbs_mlip` with `--thermo`). Do not mix it with the MEP barrier (`segments[].barrier_kcal`).
- How wide a window goes to DFT follows the project's decision; if there is none, ask the user. Do not discard hypotheses whose MLIP barriers differ only slightly on the strength of the MLIP ranking.
- Pass `segments/seg_NN/reactant.xyz`, `ts.xyz`, and `product.xyz` as one set. Reoptimize the TS with DFT (the MLIP TS is the starting structure).

```bash
python $S/qcinput.py orca opt out_c1/segments/seg_01/reactant.xyz -q 0 -m 1 --solvent toluene --name r_c1
python $S/qcinput.py orca ts  out_c1/segments/seg_01/ts.xyz       -q 0 -m 1 --solvent toluene --name ts_c1
python $S/qcinput.py orca opt out_c1/segments/seg_01/product.xyz  -q 0 -m 1 --solvent toluene --name p_c1
```

## Checking the range of the MLIP

For systems likely to lie outside the MLIP training data (ion pairs, radicals, transition metals, rare elements, TSs with strong charge separation), compare a few structures with DFT before narrowing the candidates.

1. Run DFT single points on R, TS, and P of one representative path at the MLIP geometries (`qcinput.py … sp`, or `pdb2reaction all --dft`).
2. Put the MLIP barrier and reaction energy next to the DFT//MLIP values.
3. If the difference exceeds the differences between the hypotheses to be compared, do not use the MLIP ranking to narrow the candidates; pass a wider set to DFT.

The backends and their models are described in [MLIP backends](https://t-0hmura.github.io/pdb2reaction/backends.html).

## Solvent

`--solvent <name>` adds an xTB solvation correction (the difference between solution and vacuum) to the MLIP energy. It is an approximation for narrowing candidates; the final values come from DFT with SMD. `--solvent-model anysolv` uses AnySolv instead ([setup](https://t-0hmura.github.io/pdb2reaction/backends.html#anysolv)). If xTB fails to converge, see the first row of "When a stage does not come out" above. Do not report the solvent correction of the MLIP stage and the SMD of the DFT stage as the same calculation.
