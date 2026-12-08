# The DFT stage in pdb2reaction (`-b dft`)

A third option besides ORCA and Gaussian. With PySCF (CPU) or GPU4PySCF (GPU) as the calculator, the DFT stage runs through the same pdb2reaction commands as the MLIP stage (`tsopt`, `irc`, `opt`, `freq`, `dft`). The check used the inversion of NH3 (2026-12-06, pdb2reaction 0.8.0, PySCF 2.15.0, GPU4PySCF 1.9.1; 2 CPU threads and an RTX 5070 Ti).

## What it can and cannot do

- DFT geometry optimization, TS optimization, and frequencies run on GPU. Analytic Hessians are available for meta-GGAs such as M06-2X and for SMD.
- TS optimization uses RS-P-RFO as in the MLIP stage, and `--flatten` (removes extra imaginary modes) works too.
- There is no NBO, Fukui function, or orbital cube analysis. Run the analysis in Gaussian or ORCA ([analysis.md](analysis.md)).
- `--func-basis` gives one basis set to all atoms. Per-element basis sets cannot be given, and PySCF has no basis set called SDD. Run systems with SDD on a metal in Gaussian.

## Environment

```bash
export OMP_NUM_THREADS=8 OPENBLAS_NUM_THREADS=8 MKL_NUM_THREADS=8   # match the threads requested by the job
export CUDA_PATH=/path/to/cuda                                       # when running on GPU
```

- Without a setting, numpy's OpenBLAS starts one thread per core, and on a busy node the SMD and PCM steps stall (the SCF of NH3 in SMD did not finish in 600 s; with 2 threads it took 5 s). `--dft-nprocs` sets only PySCF's OpenMP threads and does not change the OpenBLAS thread count.
- On GPU, CuPy looks for the CUDA headers when it builds kernels. Without `CUDA_PATH`, it stops with `Failed to find CUDA headers`.

## Running

An example that runs from the TS to both ends and the single points at the default level (M06-2X/6-311++G(d,p)//M06-2X/6-31G(d,p), SMD):

```bash
L="-q 0 -m 1 -b dft --solvent water --solvent-model smd --dft-engine gpu --dft-nprocs 8"
F="--func-basis m06-2x/6-31g(d,p)"
H="--hessian-calc-mode analytical"
pdb2reaction tsopt -i ts.xyz $L $F $H --dump-hess $PWD/ts_hess.npy --out-json -o ts
pdb2reaction irc -i ts/final_geometry.xyz $L $F $H --read-hess $PWD/ts_hess.npy --out-json -o irc
for e in first last; do
  pdb2reaction opt  -i irc/finished_$e.xyz $L $F --out-json -o opt_$e
  pdb2reaction freq -i opt_$e/final_geometry.xyz $L $F $H --out-json -o freq_$e
done
for s in ts opt_first opt_last; do
  pdb2reaction dft -i $s/final_geometry.xyz -q 0 -m 1 --func-basis 'm06-2x/6-311++g(d,p)' \
      --solvent water --solvent-model smd --dft-engine gpu --dft-nprocs 8 --out-json -o sp_$s
done
```

- With an MLIP backend, `--solvent` is an xTB correction; with `-b dft`, it is PySCF solvation (`--solvent-model smd`). Give the same solvent to every step.
- The default level of `-b dft` is ωB97M-V/def2-SVP. To use the default level of this skill, give `--func-basis` to every step.
- The Hessian default is finite differences (`FiniteDifference`). For DFT, add `--hessian-calc-mode analytical`. The analytic SMD Hessian keeps large arrays on the GPU, though: on a 16 GB GPU (RTX 5080), a 34-atom system ran out of memory. Use finite differences then (one Hessian took 50 min for 34 atoms on 16 threads).
- `tsopt` updates the initial Hessian and, by default, recomputes it only every 500 cycles (`hessian_recalc` in `RFO_KW` of `core/defaults.py`). The commands have no option that corresponds to Gaussian's `recalcfc`.
- Run minima such as the reactant, product, and separated reactants with `opt` → `freq` → `dft`.
- The GPU and CPU engines gave the same energy (−56.543619 hartree for the single point of the NH3 TS).

## Pass criteria

| Stage | Passes when (`result.json`) |
|---|---|
| TS | `optimization_status: converged`, `n_imaginary_modes: 1`, `saddle_validation: first_order`. View the imaginary mode in `*_trj.xyz` under `ts/vib/` |
| IRC | Optimize `finished_first.xyz` and `finished_last.xyz` with `opt`, and compare their bonds with the reactant and product using `pdb2reaction bond-summary`. `rxncoord.py mode` reads only Gaussian and ORCA outputs, so judge the direction of the mode from the IRC ends |
| Minimum | `optimization_status: converged` from `opt`; `n_imaginary: 0` from `freq` |
| Single point | `converged: true` (exit code 1 if the SCF does not converge) |

## Free energy

The `thermochemistry` of `freq` uses quasi-RRHO (cutoff 100 cm⁻¹), 298.15 K, and 1 atm, and also gives the point group and symmetry number (C3v and 3 for NH3). The cutoff is the same as the `thermo.py` default. `thermo.py` does not read pdb2reaction outputs, so compute G as follows:

- G = E (`energy_hartree` of `dft`) + `thermal_correction_free_energy_ha` (of `freq`)
- For 1 M, add RT ln 24.46 (1.89 kcal/mol at 298.15 K) to each molecule ([thermo.md](thermo.md)).

SMD implementations differ between programs, so put only pdb2reaction results in one table or diagram.

## Results of the checks

The inversion of NH3 (M06-2X, SMD water) was run in three programs.

| | pdb2reaction (CPU) | Gaussian 16 | ORCA 6.1.1 |
|---|---|---|---|
| TS imaginary frequency (cm⁻¹) | −934 | −946 | −931 |
| ΔE‡ (6-311++G(d,p) single points, kcal/mol) | 5.47 | 5.51 | 5.47 |

In the 11-reaction test ([coverage.md](coverage.md)), one run whose Gaussian TS optimization did not converge (the first step of the chymotrypsin model, 34 atoms, charge −1) was run from the MLIP TS at the same level (RTX 5080, finite-difference Hessian). It did not converge in pdb2reaction either within the limit of 200 cycles: from cycle 5 it moved to the product side and stayed there, the same failure as in Gaussian.
