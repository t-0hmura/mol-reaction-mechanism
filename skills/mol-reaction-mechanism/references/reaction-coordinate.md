# Choosing the reaction coordinate

The reaction coordinate is a mechanism hypothesis written out as the set of forming and breaking bonds. This page covers how to choose that set, how to turn it into a scan specification, and how to check that a TS belongs to the hypothesis. How scan stages work (concerted and stepwise stages, and which coordinates each stage must include) is in "Decide how to split the reaction" of [Tips for studying reaction mechanisms](https://t-0hmura.github.io/pdb2reaction/mechanism-tips.html#decide-how-to-split-the-reaction).

```bash
S=/path/to/mol-reaction-mechanism/scripts
```

## First steps for choosing the reaction coordinate

| Available information | Action |
|---|---|
| Reactant and product structures | Map the atoms, then list the bond changes with `rxncoord.py bonds R.xyz P.xyz` ("Bond changes" below) |
| Only a mechanism hypothesis (no product structure) | Give the hypothetical bonds with `--form` and `--break` |
| No known reactive site | List candidate pairs with "Candidate reactive sites" below, then go to the rows above |

## Bond changes

```bash
python $S/rxncoord.py bonds r.xyz p.xyz
```

```
kind	pair	d_R	d_P	sum_rcov
formed	C2-C17	2.880	1.540	1.52
broken	C12-O14	1.430	2.907	1.42
length	C1-O14	1.430	1.258	1.42
…
concerted	-s '[(2, 17, 1.54)]'
crest ts.xyz -constrain 2,12,14,17
pairs	2-17,12-14
```

- `formed` and `broken` are pairs whose bond appears or disappears; `length` is a bond that stays but changes by more than 0.10 Å (a change of bond order). A bond is detected as in pdb2reaction `bond-summary` (1.2 times the sum of covalent radii).
- The `-s` line is a pdb2reaction scan specification that shortens each forming bond to its length in the product. The `crest … -constrain` line gives the atoms to hold in the TS conformer search ([conformers.md](conformers.md)). The `pairs` line is the input for `mode` and `sync` below.
- Without a product structure: `rxncoord.py bonds r.xyz --form 2-17 --break 12-14`. The target distance is the sum of covalent radii.
- The script stops if the element order differs between the two structures. Build the product by moving the coordinates of the reactant XYZ. Among equivalent atoms (the three H of a methyl group, the two O of a carboxylate), pick the one closest to the reaction partner in the reactant conformer.
- If a forming pair has a long `d_R` (a bimolecular reaction), start from a conformer of the complex in which the reacting atoms face each other.

## Order hypotheses

When two or more bonds form or break, whether they change together (concerted) or one after another (stepwise) is a hypothesis. Do not fix it before the calculation.

1. With both reactant and product, first run Endpoint mode with `--refine-path`. If the path splits where bonds change, each segment is a candidate step of a stepwise mechanism.
2. When starting from a scan, run the `concerted` line (all bonds in one stage) and the `staged_N` lines (one bond per stage, one line per order) from `rxncoord.py bonds`, each hypothesis in its own output directory. If a reaction has more than six orders, keep the orders whose intermediates can be written as stable species (charges and valences balance; observed or trapped in experiments), and record why the others were dropped.
3. Run all hypotheses from the same reactant conformer at the same level, and compare them by the highest TS measured from the common reactant.
4. Count the steps by the TSs found, not by the number of `-s` stages. A concerted scan can split into two TSs, and a staged scan can merge into one.
5. A scan also accepts `--refine-path`. When a stage with several bond changes gives only one TS, or a stage gives no segment, see "Fixes for failed stages" in [mlip.md](mlip.md).

To choose which hypotheses go to DFT, follow "Choosing candidates for DFT" in [mlip.md](mlip.md). Record the dropped hypotheses as well: their bond changes, scan specification, result, and the reason for dropping them.

## Candidate reactive sites (product not known)

For each reactant, list the atoms likely to react from its electronic structure. These are candidates, not a ranking: the indices describe an isolated molecule and ignore steric hindrance, solvent, and the partner molecule.

1. Fukui functions: for each reactant, run the three inputs of `qcinput.py … fukui` and read `elec.py fukui` ([analysis.md](analysis.md)). Take two or three atoms with large f⁻ on the nucleophile and two or three with large f⁺ on the electrophile.
2. NBO (Gaussian): run `qcinput.py g16 analysis` on the complex, and read the intermolecular donor–acceptor pairs (lone pair LP or bond BD to antibond BD* or empty LP*) from the second-order perturbation energies of `elec.py nbo`. In the water dimer, the LP(O) → BD*(O–H) interaction of the hydrogen bond comes first at 10.8 kcal/mol.
3. For each candidate pair, write a scan specification with `rxncoord.py bonds r.xyz --form i-j` and run it with the MLIP. Keep a pair as a hypothesis only if the end of the scan, optimized without restraints, is a product or intermediate that can be written as a stable species.

How many candidates to try and which to keep follow the project's decision. If there is none, ask the user.

## Assignment of the TS to a hypothesis

Check numerically, not by eye, that the imaginary mode moves the reacting bonds. Run this on the frequency output of the DFT TS.

```bash
python $S/rxncoord.py mode ts_opt.out --rp r.xyz p.xyz
```

```
# ts_opt.out: mode 1, -1118.1 cm-1 (1 imaginary in all), pairs within 3.0 A ranked by |s|
pair	kind	d_TS	s	|s|/max	rank	moves	as_expected
H1-N3	formed	1.433	-0.770	1.00	1/3	shortens	yes
H1-C2	broken	1.183	+0.222	0.29	2/3	lengthens	yes
# share of the squared displacement on the atoms of these pairs: 1.00
```

- `s` is the change of the interatomic distance along the imaginary mode (the mode displacement projected onto the interatomic direction). The sign of the mode is set toward the product (forming bonds shorten).
- A pass: every `as_expected` is `yes`, and the forming and breaking pairs are at the top of `rank`.
- `NO` in `as_expected`: the TS belongs to another step or another reaction.
- Only some pairs move and the others have `|s|/max` near 0: the TS is one step of a multistep reaction. The remaining bonds change at another TS; optimize the IRC ends and check for an intermediate.
- Pairs outside the hypothesis rank at the top (a conformational rotation, the motion of another H): the imaginary mode is a different motion; find the TS again.
- Without reactant and product structures, give the pairs with `--pairs 1-3,1-2`. Forming and breaking are then unknown, so `as_expected` is empty and the sign is set so that the pair that moves most lengthens. Check that the pairs have opposite signs (one shortens while the other lengthens).
- For a mode other than the imaginary one, use `--mode K`.

This check is a cheap test before the IRC and does not replace it. Connectivity is shown by comparing the bonds of the optimized IRC ends with the reactant and product ("Pass criteria" in SKILL.md).

## Concerted, stepwise, and synchronous

Keep the terms apart. Concerted means one TS connects reactant and product (the IRC ends are the reactant and product). Stepwise means there is a minimum (an intermediate) in between. Synchronous means several bond changes have advanced to the same extent at the TS. A concerted reaction can be asynchronous.

```bash
# Analysis of R, TS, and P (same program, same atom order)
python $S/qcinput.py g16 analysis r.xyz  -q 0 -m 1 --solvent toluene --name r_ana     # likewise ts.xyz and p.xyz
python $S/rxncoord.py sync r_ana.log ts_ana.log p_ana.log --rp r.xyz p.xyz
```

```
pair	kind	B_R	B_TS	B_P	dB
H1-N3	formed	0.018	0.291	0.778	0.359
H1-C2	broken	0.929	0.603	0.027	0.361
# dB_av = 0.360 (early, reactant-like TS)
# asynchronicity A = 0.004, synchronicity Sy = 1 - A = 0.996 over 2 bonds (A = 0: fully synchronous)
```

- δB_i = (B_i^TS − B_i^R)/(B_i^P − B_i^R) is the fraction of the bond-order change of bond i reached at the TS. The average δB_av tells how early the TS is (below 0.5, reactant-like).
- Asynchronicity A = Σ(|δB_i − δB_av|/δB_av)/(2n − 2), where n is the number of bonds directly involved. A = 0 is fully synchronous; A near 1 means one bond runs ahead alone (Moyano, Pericàs, Valentí, *J. Org. Chem.* **1989**, *54*, 573, eqs 2 and 3; DOI 10.1021/jo00264a014).
- `--rp` takes only the pairs whose bond appears or disappears. To also count pairs that stay bonded but change bond order (the `length` rows of `bonds`), pass all pairs with `--pairs`. State which pairs were counted.
- Bond orders are Wiberg in Gaussian and Mayer in ORCA; do not compare values across them (A for HCN ⇌ HNC is 0.004 with Wiberg and 0.157 with Mayer). To compare reactions, use one program at one level. ORCA does not print Mayer bond orders below 0.1, so they are taken as 0.

To follow the changes along the IRC, extract IRC points and run the same analysis on them.

```bash
python $S/qcout.py split ts_irc_IRC_F_trj.xyz --prefix irc_f      # ORCA (backward: _IRC_B_trj.xyz); for Gaussian, qcout.py irc
# after running qcinput.py … analysis on the chosen points
python $S/elec.py table irc_f_005_ana.out irc_f_010_ana.out irc_f_015_ana.out --pairs 2-17,12-14
```

The farther apart along the path the points where each bond order has changed halfway, the more asynchronous the reaction. If the energy keeps falling but passes a flat shoulder where only one bond change is complete, report a concerted reaction with two separated events, not a stepwise mechanism (an intermediate is only a confirmed minimum).

## Checks performed

`bonds`, `mode`, and `sync` were run on HCN ⇌ HNC with both ORCA and Gaussian outputs. For the reactant and product of the aromatic Claisen rearrangement, `bonds` agreed with `pdb2reaction bond-summary` (2026-12-04). The Sy formula reproduces A = 0.211 from the values in Table V of the original paper.
