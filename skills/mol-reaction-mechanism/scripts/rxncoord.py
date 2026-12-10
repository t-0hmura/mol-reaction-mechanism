#!/usr/bin/env python3
"""Reaction coordinate: from bond changes to scan lists, and checks of a TS against them.

  rxncoord.py bonds R.xyz [P.xyz] [--form 3-11,...] [--break 4-14,...] [--factor 1.2]
      Bonds formed and broken between an atom-mapped reactant and product (same atoms,
      same order), the pdb2reaction scan lists (-s) that drive them, and the atoms to
      hold in a constrained conformer search of the TS. Without P.xyz, name the bonds
      of the hypothesis with --form / --break.

  rxncoord.py mode TS_OUTPUT (--rp R.xyz P.xyz | --pairs 3-11,4-14) [--mode K] [--within 3.0] [--top 8]
      How much each atom pair stretches along the imaginary mode of a TS frequency job
      (ORCA .out or Gaussian .log): s_ij = (u_j - u_i) . e_ij, with u the normalised
      Cartesian displacements. With --rp the mode is oriented toward the product and
      each changing bond is compared with what the reaction needs.

  rxncoord.py sync R_OUT TS_OUT P_OUT (--rp R.xyz P.xyz | --pairs 3-11,4-14)
      Progress of each changing bond at the TS from bond orders (Wiberg in Gaussian,
      Mayer in ORCA; outputs of `qcinput.py ... analysis`):
        dB_i = (B_i(TS) - B_i(R)) / (B_i(P) - B_i(R)),  dB_av = mean of dB_i,
        asynchronicity A = sum_i (|dB_i - dB_av| / dB_av) / (2n - 2),  synchronicity Sy = 1 - A
      (Moyano, Pericas, Valenti, J. Org. Chem. 1989, 54, 573, eqs 2 and 3; n = number of
      bonds directly involved). A = 0: all bonds have changed to the same extent at the TS;
      dB_av < 0.5: early (reactant-like) TS.

Atom numbers are 1-based and follow the XYZ order. A pair is bonded when its distance
is at most --factor times the sum of the covalent radii (Cordero et al., Dalton Trans.
2008, 2832), the criterion `pdb2reaction bond-summary` uses. Standard library only.
"""
import argparse
import itertools
import math
import os
import sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import qcout  # noqa: E402

RCOV = {
    "H": 0.31, "He": 0.28, "Li": 1.28, "Be": 0.96, "B": 0.84, "C": 0.76, "N": 0.71, "O": 0.66,
    "F": 0.57, "Ne": 0.58, "Na": 1.66, "Mg": 1.41, "Al": 1.21, "Si": 1.11, "P": 1.07, "S": 1.05,
    "Cl": 1.02, "Ar": 1.06, "K": 2.03, "Ca": 1.76, "Sc": 1.70, "Ti": 1.60, "V": 1.53, "Cr": 1.39,
    "Mn": 1.39, "Fe": 1.32, "Co": 1.26, "Ni": 1.24, "Cu": 1.32, "Zn": 1.22, "Ga": 1.22, "Ge": 1.20,
    "As": 1.19, "Se": 1.20, "Br": 1.20, "Kr": 1.16, "Rb": 2.20, "Sr": 1.95, "Y": 1.90, "Zr": 1.75,
    "Nb": 1.64, "Mo": 1.54, "Tc": 1.47, "Ru": 1.46, "Rh": 1.42, "Pd": 1.39, "Ag": 1.45, "Cd": 1.44,
    "In": 1.42, "Sn": 1.39, "Sb": 1.39, "Te": 1.38, "I": 1.39, "Xe": 1.40, "Cs": 2.44, "Ba": 2.15,
    "La": 2.07, "Ce": 2.04, "Pr": 2.03, "Nd": 2.01, "Pm": 1.99, "Sm": 1.98, "Eu": 1.98, "Gd": 1.96,
    "Tb": 1.94, "Dy": 1.92, "Ho": 1.92, "Er": 1.89, "Tm": 1.90, "Yb": 1.87, "Lu": 1.87, "Hf": 1.75,
    "Ta": 1.70, "W": 1.62, "Re": 1.51, "Os": 1.44, "Ir": 1.41, "Pt": 1.36, "Au": 1.36, "Hg": 1.32,
    "Tl": 1.45, "Pb": 1.46, "Bi": 1.48, "Po": 1.40, "At": 1.50, "Rn": 1.50,
}


def read_xyz(path):
    with open(path) as fh:
        lines = fh.read().splitlines()
    n = int(lines[0].split()[0])
    atoms = []
    for ln in lines[2:2 + n]:
        p = ln.split()
        sym = p[0].capitalize()
        if sym not in RCOV:
            sys.exit("%s: no covalent radius for %s" % (path, p[0]))
        atoms.append((sym, float(p[1]), float(p[2]), float(p[3])))
    if len(atoms) != n:
        sys.exit("%s: header says %d atoms, found %d" % (path, n, len(atoms)))
    return atoms


def dist(a, b):
    return math.sqrt(sum((a[k] - b[k]) ** 2 for k in (1, 2, 3)))


def rsum(a, b):
    return RCOV[a[0]] + RCOV[b[0]]


def parse_pairs(spec):
    out = []
    for part in (spec or "").split(","):
        if not part.strip():
            continue
        a, b = part.split("-")
        a, b = int(a), int(b)
        if a == b:
            sys.exit("pair %s names one atom twice" % part)
        out.append((min(a, b), max(a, b)))
    return out


def same_atoms(r, p, name_r, name_p):
    if [a[0] for a in r] != [a[0] for a in p]:
        sys.exit("%s and %s do not list the same elements in the same order; "
                 "map the atoms first (build the product from the reactant file)" % (name_r, name_p))


def bond_changes(r, p, factor):
    formed, broken, shifted = [], [], []
    n = len(r)
    for i in range(n):
        for j in range(i + 1, n):
            lim = factor * rsum(r[i], r[j])
            dr, dp = dist(r[i], r[j]), dist(p[i], p[j])
            br, bp = dr <= lim, dp <= lim
            if bp and not br:
                formed.append((i + 1, j + 1, dr, dp))
            elif br and not bp:
                broken.append((i + 1, j + 1, dr, dp))
            elif br and bp and abs(dp - dr) > 0.10:
                shifted.append((i + 1, j + 1, dr, dp))
    return formed, broken, shifted


def label(atoms, i, j):
    return "%s%d-%s%d" % (atoms[i - 1][0], i, atoms[j - 1][0], j)


def literal(tuples):
    return "'[" + ", ".join("(%d, %d, %.2f)" % t for t in tuples) + "]'"


def cmd_bonds(args):
    r = read_xyz(args.r)
    formed, broken, shifted = [], [], []
    if args.p:
        p = read_xyz(args.p)
        same_atoms(r, p, args.r, args.p)
        formed, broken, shifted = bond_changes(r, p, args.factor)
    for i, j in parse_pairs(args.form):
        if not any((i, j) == t[:2] for t in formed):
            formed.append((i, j, dist(r[i - 1], r[j - 1]), None))
    for i, j in parse_pairs(args.brk):
        if not any((i, j) == t[:2] for t in broken):
            broken.append((i, j, dist(r[i - 1], r[j - 1]), None))
    if not formed and not broken:
        print("no bond is formed or broken (same connectivity in both structures)")
        return 0

    print("kind\tpair\td_R\td_P\tsum_rcov")
    for kind, rows in (("formed", formed), ("broken", broken), ("length", shifted)):
        for i, j, dr, dp in rows:
            print("%s\t%s\t%.3f\t%s\t%.2f" % (kind, label(r, i, j), dr,
                                              "%.3f" % dp if dp is not None else "",
                                              rsum(r[i - 1], r[j - 1])))
    if shifted:
        print("# length: bonded in both structures, length changes by more than 0.10 A (bond-order change)")

    # scan targets: the product distance, or the sum of covalent radii when no product is given
    def target(row):
        i, j, dr, dp = row
        return (i, j, dp if dp is not None else rsum(r[i - 1], r[j - 1]))
    drive = [target(x) for x in formed]
    what = "formed bonds"
    if not drive:
        drive = [target(x) for x in broken if x[3] is not None]
        what = "broken bonds (nothing is formed)"
    if drive:
        print("\n# pdb2reaction scan lists from R, driving the %s" % what)
        print("concerted\t-s %s" % literal(drive))
        if len(drive) > 1:
            orders = list(itertools.permutations(drive))
            for k, order in enumerate(orders[:args.max_orders], 1):
                print("staged_%d\t-s %s" % (k, " ".join(literal([t]) for t in order)))
            if len(orders) > args.max_orders:
                print("# %d orders in all; %d shown (--max-orders)" % (len(orders), args.max_orders))
    elif broken:
        print("\n# only bonds to break and no product: give P.xyz, or scan the distance yourself")
    atoms = sorted({a for row in formed + broken for a in row[:2]})
    print("\n# atoms of the changing bonds (hold these in a constrained conformer search of the TS)")
    print("crest ts.xyz -constrain %s" % ",".join(str(a) for a in atoms))
    print("pairs\t%s" % ",".join("%d-%d" % x[:2] for x in formed + broken))
    return 0


def pairs_from_args(args, atoms_ref=None):
    """-> list of (i, j, kind) with kind 'formed', 'broken' or None."""
    if args.rp:
        r, p = read_xyz(args.rp[0]), read_xyz(args.rp[1])
        same_atoms(r, p, args.rp[0], args.rp[1])
        if atoms_ref is not None and [a[0] for a in r] != [a[0] for a in atoms_ref]:
            sys.exit("the atoms of %s differ from those of the output file" % args.rp[0])
        formed, broken, _ = bond_changes(r, p, args.factor)
        out = [(i, j, "formed") for i, j, _, _ in formed] + [(i, j, "broken") for i, j, _, _ in broken]
        if not out:
            sys.exit("no bond is formed or broken between %s and %s" % tuple(args.rp))
        return out
    if args.pairs:
        return [(i, j, None) for i, j in parse_pairs(args.pairs)]
    sys.exit("give --rp R.xyz P.xyz or --pairs")


def cmd_mode(args):
    atoms, freqs, modes = qcout.normal_modes(args.file)
    if not modes:
        sys.exit("%s: no normal modes found (was it a frequency job?)" % args.file)
    for a in atoms:
        if a[0] not in RCOV:
            sys.exit("no covalent radius for %s" % a[0])
    if args.mode:
        k = args.mode - 1
    else:
        k = min(range(len(freqs)), key=lambda x: freqs[x])
        if freqs[k] >= 0:
            sys.exit("%s: no imaginary frequency (lowest %.1f cm-1); use --mode K for a real mode"
                     % (args.file, freqs[k]))
    u = modes[k]
    sel = pairs_from_args(args, atoms)
    n = len(atoms)

    def stretch(i, j):
        a, b = atoms[i - 1], atoms[j - 1]
        d = dist(a, b)
        e = [(b[c] - a[c]) / d for c in (1, 2, 3)]
        return sum((u[j - 1][c] - u[i - 1][c]) * e[c] for c in range(3)), d

    allp = []
    for i in range(1, n + 1):
        for j in range(i + 1, n + 1):
            s, d = stretch(i, j)
            if d <= args.within or any((i, j) == x[:2] for x in sel):
                allp.append((abs(s), s, d, i, j))
    allp.sort(reverse=True)
    smax = allp[0][0] or 1.0
    rank = {(x[3], x[4]): r for r, x in enumerate(allp, 1)}

    # phase: toward the product (formed bonds shorten, broken bonds lengthen) when the kinds are known
    sign = 1.0
    if any(kind for _, _, kind in sel):
        score = sum((-1.0 if kind == "formed" else 1.0) * stretch(i, j)[0] for i, j, kind in sel)
        sign = -1.0 if score < 0 else 1.0
    else:
        i, j, _ = max(sel, key=lambda x: abs(stretch(x[0], x[1])[0]))
        sign = -1.0 if stretch(i, j)[0] < 0 else 1.0

    nimag = sum(1 for f in freqs if f < 0)
    print("# %s: mode %d, %.1f cm-1 (%d imaginary in all), pairs within %.1f A ranked by |s|"
          % (args.file, k + 1, freqs[k], nimag, args.within))
    print("pair\tkind\td_TS\ts\t|s|/max\trank\tmoves\tas_expected")
    ok_all = True
    for i, j, kind in sel:
        s, d = stretch(i, j)
        s *= sign
        moves = "lengthens" if s > 0 else "shortens"
        exp = ""
        if kind:
            good = (kind == "formed" and s < 0) or (kind == "broken" and s > 0)
            exp = "yes" if good else "NO"
            ok_all = ok_all and good
        print("%s\t%s\t%.3f\t%+.3f\t%.2f\t%d/%d\t%s\t%s"
              % (label(atoms, i, j), kind or "", d, s, abs(s) / smax, rank[(i, j)], len(allp), moves, exp))
    tot = sum(x * x for v in u for x in v) or 1.0
    on = {a for i, j, _ in sel for a in (i, j)}
    part = sum(x * x for a in on for x in u[a - 1]) / tot
    print("# share of the squared displacement on the atoms of these pairs: %.2f" % part)
    print("# largest stretches in this mode")
    for a, s, d, i, j in allp[:args.top]:
        mark = "*" if any((i, j) == x[:2] for x in sel) else ""
        print("%s\t%.3f\t%+.3f\t%s" % (label(atoms, i, j), d, s * sign, mark))
    if any(kind for _, _, kind in sel) and not ok_all:
        print("# WARNING: a changing bond moves against the reaction in this mode; "
              "this TS may belong to another step or another reaction")
    return 0


def cmd_sync(args):
    ds = [qcout.parse(f) for f in (args.r, args.ts, args.p)]
    kinds, bos = [], []
    for d in ds:
        found = None
        for kind in ("wiberg", "mayer"):
            if kind in d.get("bond_orders", {}):
                found = kind
                break
        if not found:
            sys.exit("%s: no bond orders (run `qcinput.py ... analysis` on this structure)" % d["path"])
        kinds.append(found)
        bos.append(d["bond_orders"][found])
    if len(set(kinds)) > 1:
        sys.exit("bond orders of different kinds (%s); use one program for R, TS and P" % ", ".join(kinds))
    sel = pairs_from_args(args, ds[1]["atoms"])
    atoms = ds[1]["atoms"]
    print("# %s bond orders; pairs not printed by the program count as 0" % kinds[0])
    print("pair\tkind\tB_R\tB_TS\tB_P\tdB")
    dbs = []
    for i, j, kind in sel:
        b = [bo.get((i, j), 0.0) for bo in bos]
        if abs(b[2] - b[0]) < 0.05:
            print("%s\t%s\t%.3f\t%.3f\t%.3f\t(bond order changes by less than 0.05; left out)"
                  % (label(atoms, i, j), kind or "", b[0], b[1], b[2]))
            continue
        db = (b[1] - b[0]) / (b[2] - b[0])
        dbs.append(db)
        print("%s\t%s\t%.3f\t%.3f\t%.3f\t%.3f" % (label(atoms, i, j), kind or "", b[0], b[1], b[2], db))
    if not dbs:
        sys.exit("no pair with a bond-order change")
    av = sum(dbs) / len(dbs)
    print("# dB_av = %.3f (%s TS)" % (av, "early, reactant-like" if av < 0.5 else "late, product-like"))
    if len(dbs) > 1 and abs(av) > 1e-6:
        asy = sum(abs(x - av) for x in dbs) / abs(av) / (2 * len(dbs) - 2)
        print("# asynchronicity A = %.3f, synchronicity Sy = 1 - A = %.3f over %d bonds "
              "(A = 0: fully synchronous)" % (asy, 1.0 - asy, len(dbs)))
    else:
        print("# synchronicity needs at least two changing bonds")
    return 0


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    sub = ap.add_subparsers(dest="cmd", required=True)
    a = sub.add_parser("bonds", help="bond changes, scan lists and atoms to constrain")
    a.add_argument("r")
    a.add_argument("p", nargs="?")
    a.add_argument("--form", help="bonds to form, e.g. 3-11,5-9 (hypothesis without a product)")
    a.add_argument("--break", dest="brk", help="bonds to break")
    a.add_argument("--factor", type=float, default=1.2)
    a.add_argument("--max-orders", type=int, default=6, help="staged orders to print")
    a.set_defaults(fn=cmd_bonds)
    for name, fn, hlp in (("mode", cmd_mode, "stretch of atom pairs along the imaginary mode"),
                          ("sync", cmd_sync, "bond-order progress at the TS and synchronicity")):
        a = sub.add_parser(name, help=hlp)
        if name == "mode":
            a.add_argument("file")
            a.add_argument("--mode", type=int, help="vibration number (1-based) instead of the imaginary mode")
            a.add_argument("--within", type=float, default=3.0, help="rank the pairs closer than this (A)")
            a.add_argument("--top", type=int, default=8)
        else:
            a.add_argument("r")
            a.add_argument("ts")
            a.add_argument("p")
        a.add_argument("--rp", nargs=2, metavar=("R.xyz", "P.xyz"), help="take the changing bonds from R and P")
        a.add_argument("--pairs", help="atom pairs, e.g. 3-11,4-14")
        a.add_argument("--factor", type=float, default=1.2)
        a.set_defaults(fn=fn)
    args = ap.parse_args()
    return args.fn(args)


if __name__ == "__main__":
    sys.exit(main())
