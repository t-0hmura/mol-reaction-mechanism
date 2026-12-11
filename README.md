# `mol-reaction-mechanism` skill v1.0.0

[![License](https://img.shields.io/github/license/t-0hmura/mol-reaction-mechanism)](LICENSE) [![Release](https://img.shields.io/github/v/release/t-0hmura/mol-reaction-mechanism)](https://github.com/t-0hmura/mol-reaction-mechanism/releases/latest)

This **skill** plugin lets **AI agents** study **reaction mechanisms of small molecules** (organic molecules, organocatalysts and small complexes) with computational chemistry. From a reaction and its proposed mechanisms, the agent finds the transition states (TSs) and reports Gibbs energy profiles and electronic-structure analyses.

The agent searches conformers with CREST, finds reaction paths and TS candidates with machine-learning interatomic potentials (MLIPs) in [pdb2reaction](https://github.com/t-0hmura/pdb2reaction), and confirms them with DFT in ORCA, Gaussian or pdb2reaction.

## Example

> With the mol-reaction-mechanism skill, find the TS of the aromatic Claisen rearrangement of allyl phenyl ether in toluene, and compute ΔG‡ and ΔG at 298.15 K.

In the end-to-end test of the skill on this reaction, the agent found one concerted TS and obtained ΔG‡ = 39.30 kcal/mol and ΔG = 10.89 kcal/mol in Gaussian (39.41 and 11.00 kcal/mol in ORCA).

## Installation

Ask your AI agent to "install the skill from https://github.com/t-0hmura/mol-reaction-mechanism". You can install it in one of the ways in [this document](docs/install.md) that fits your environment.

## Usage

Ask the agent to study a reaction, as in the example above. The agent asks about anything the request leaves open (charge, multiplicity, solvent, level of theory, conformer window), then works through the stages below and checks each result against the pass criteria.

| Stage | Agent's work |
|---|---|
| Reaction coordinate | Lists the forming and breaking bonds of each proposed mechanism and turns them into scan specifications |
| Conformer search | Searches conformers of reactants, products, complexes and TSs with CREST and xtb |
| MLIP | Finds reaction paths and TS candidates with pdb2reaction and checks them by IRC |
| DFT | Optimizes minima and TSs, runs frequencies and IRC, and computes single points in SMD with ORCA, Gaussian or pdb2reaction |
| Free energy | Builds Gibbs energy tables, conformer averages, energy diagrams and rate constants |
| Analysis | Computes charges, bond orders, NBO, orbitals, Fukui functions and distortion/interaction |

Bundled Python scripts write the ORCA and Gaussian inputs, judge the outputs, project the TS imaginary mode onto the reacting bonds and build the free-energy tables. The default level of theory is M06-2X/6-311++G(d,p)//M06-2X/6-31G(d,p) in SMD (M06 for systems with a metal). For higher accuracy, the skill specifies ωB97M-V/def2-TZVPP//ωB97M-V/def2-SVP in ORCA.

## Validation

The whole workflow was run on the aromatic Claisen rearrangement, and the MLIP and DFT stages on 11 test reactions (16 systems of 7–48 atoms, including anions, radicals and Zn complexes). In the MLIP stage, a TS that passed the checks was found for 23 of 25 steps. In the DFT stage, 21 of 31 TS optimizations converged in Gaussian, and all 7 in ORCA. The results and the status of each procedure are in [coverage.md](skills/mol-reaction-mechanism/references/coverage.md).

## Limitations

- A DFT TS optimization started from an MLIP TS may not converge (10 of 31 Gaussian runs in the test). The skill gives the checks and reruns to try, and records the step as having no TS when they fail.
- Some procedures have not been run, such as bond scans and constraints in DFT, QST2/QST3, heavy elements with ECPs, open-shell transition metals and kinetic isotope effects. For these, the agent runs one input and reads its output before relying on it.
- NBO analysis and SDD basis sets on metals need Gaussian.

## License

The `mol-reaction-mechanism` skill is distributed under the Apache License 2.0. See `LICENSE` for details.

## Help

If you have questions, bug reports or feature requests, please post them in [Issues](https://github.com/t-0hmura/mol-reaction-mechanism/issues).
