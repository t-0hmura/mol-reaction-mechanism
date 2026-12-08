#!/usr/bin/env python3
"""Electronic-structure summaries from ORCA 6 / Gaussian 16 outputs (standard library only).

  elec.py summary FILE...
      frontier orbitals, dipole, <S**2>, atomic charges and bond orders of each file
  elec.py table FILE... [--scheme hirshfeld] [--pairs 1-2,2-5]
      one column per file (e.g. R, TS, P or IRC points): charges, and bond orders of the pairs
  elec.py fukui N.out ANION.out CATION.out [--scheme hirshfeld]
      condensed Fukui functions and global indices from three single points at one geometry
  elec.py nbo FILE [--top 15] [--min 2.0]
      strongest donor-acceptor interactions of a Gaussian NBO 3.1 analysis
  elec.py distort --ts TS.out --frag-ts A_ts.out B_ts.out --frag-opt A.out B.out
      distortion/interaction (activation strain) from single points of the fragments

Atom numbers are 1-based. Charge schemes: mulliken, loewdin, hirshfeld, mbis, chelpg (ORCA);
mulliken, hirshfeld, cm5, npa (Gaussian). Which ones exist depends on the input keywords.
"""
import argparse
import os
import re
import sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import qcout  # noqa: E402

EV = 27.211386245988
KCAL = 627.509474063


def parse_pairs(spec):
    out = []
    for p in spec.split(","):
        a, b = p.split("-")
        a, b = int(a), int(b)
        out.append((min(a, b), max(a, b)))
    return out


def bond_orders(d):
    for kind in ("wiberg", "mayer"):
        if kind in d["bond_orders"]:
            return kind, d["bond_orders"][kind]
    return None, {}


def cmd_summary(args):
    for p in args.files:
        d = qcout.parse(p)
        print("# %s (%s%s)" % (p, d["program"], "" if d["ok"] else ", DID NOT TERMINATE NORMALLY"))
        print("charge %s  multiplicity %s  energy %s Eh" % (d["charge"], d["mult"], d["energy"]))
        for spin, h, l in qcout.homo_lumo(d):
            print("%s: HOMO %.5f Eh (%.2f eV)  LUMO %.5f Eh (%.2f eV)  gap %.2f eV"
                  % (spin, h, h * EV, l, l * EV, (l - h) * EV))
        if d["dipole_D"] is not None:
            print("dipole %.3f D" % d["dipole_D"])
        if d["S2"] is not None:
            s = ((d["mult"] or 1) - 1) / 2.0
            print("<S**2> %.4f (exact %.4f)" % (d["S2"], s * (s + 1)))
        if d.get("stability"):
            print("wavefunction: %s" % d["stability"])
        schemes = sorted(d["charges"])
        spins = sorted(d["spins"])
        if schemes:
            print("atom\telem\t" + "\t".join(schemes) + "".join("\tspin_%s" % s for s in spins))
            for i, a in enumerate(d["atoms"]):
                row = ["%d" % (i + 1), a[0]]
                row += ["%.4f" % d["charges"][s][i] if i < len(d["charges"][s]) else "" for s in schemes]
                row += ["%.4f" % d["spins"][s][i] if i < len(d["spins"][s]) else "" for s in spins]
                print("\t".join(row))
        kind, bo = bond_orders(d)
        if bo:
            big = sorted((k, v) for k, v in bo.items() if v >= args.min_bo)
            print("%s bond orders >= %.2f: " % (kind, args.min_bo) +
                  "  ".join("%d%s-%d%s %.3f" % (a, d["atoms"][a - 1][0], b, d["atoms"][b - 1][0], v)
                            for (a, b), v in big))
        print()
    return 0


def cmd_table(args):
    ds = [qcout.parse(p) for p in args.files]
    n = len(ds[0]["atoms"])
    elems = [a[0] for a in ds[0]["atoms"]]
    for d in ds:
        if [a[0] for a in d["atoms"]] != elems:
            sys.exit("%s: atoms differ from %s (same atoms in the same order are required)"
                     % (d["path"], ds[0]["path"]))
        if args.scheme not in d["charges"]:
            sys.exit("%s: no %s charges (found: %s)" % (d["path"], args.scheme, ", ".join(sorted(d["charges"])) or "none"))
    names = [os.path.basename(p) for p in args.files]
    print("# %s charges" % args.scheme)
    print("atom\telem\t" + "\t".join(names))
    for i in range(n):
        print("%d\t%s\t" % (i + 1, elems[i]) + "\t".join("%.4f" % d["charges"][args.scheme][i] for d in ds))
    if args.pairs:
        kinds = [bond_orders(d)[0] for d in ds]
        print("# bond orders (%s)" % ", ".join(sorted(set(k or "none" for k in kinds))))
        print("pair\t" + "\t".join(names))
        for a, b in parse_pairs(args.pairs):
            row = []
            for d in ds:
                v = bond_orders(d)[1].get((a, b))
                row.append("%.3f" % v if v is not None else "<0.1" if bond_orders(d)[0] == "mayer" else "")
            print("%d%s-%d%s\t" % (a, elems[a - 1], b, elems[b - 1]) + "\t".join(row))
        print("# distances (angstrom)")
        for a, b in parse_pairs(args.pairs):
            row = []
            for d in ds:
                pa, pb = d["atoms"][a - 1], d["atoms"][b - 1]
                row.append("%.3f" % sum((pa[k] - pb[k]) ** 2 for k in (1, 2, 3)) ** 0.5)
            print("%d%s-%d%s\t" % (a, elems[a - 1], b, elems[b - 1]) + "\t".join(row))
    return 0


def cmd_fukui(args):
    n, an, cat = (qcout.parse(p) for p in (args.neutral, args.anion, args.cation))
    if an["charge"] != n["charge"] - 1 or cat["charge"] != n["charge"] + 1:
        sys.exit("charges must be q, q-1, q+1 (got %s, %s, %s)" % (n["charge"], an["charge"], cat["charge"]))
    for d in (n, an, cat):
        if args.scheme not in d["charges"]:
            sys.exit("%s: no %s charges" % (d["path"], args.scheme))
        if not d["ok"]:
            sys.exit("%s did not terminate normally" % d["path"])
    for d in (an, cat):
        if max(abs(a[k] - b[k]) for a, b in zip(d["atoms"], n["atoms"]) for k in (1, 2, 3)) > 1e-3:
            # Gaussian reorients; compare interatomic distances instead
            def dist(x):
                return [sum((p[k] - q[k]) ** 2 for k in (1, 2, 3)) ** 0.5 for i, p in enumerate(x) for q in x[:i]]
            if max(abs(a - b) for a, b in zip(dist(d["atoms"]), dist(n["atoms"]))) > 1e-3:
                sys.exit("%s is not at the geometry of %s" % (d["path"], n["path"]))
    ip = (cat["energy"] - n["energy"]) * EV
    ea = (n["energy"] - an["energy"]) * EV
    mu = -(ip + ea) / 2.0
    eta = ip - ea
    print("# vertical IP %.3f eV, EA %.3f eV, chemical potential %.3f eV, hardness %.3f eV, "
          "electrophilicity index %.3f eV" % (ip, ea, mu, eta, mu * mu / (2.0 * eta)))
    print("# condensed Fukui functions from %s charges: f+ = q(N) - q(N+1), f- = q(N-1) - q(N)" % args.scheme)
    print("atom\telem\tq_N\tf+\tf-\tf0\tdual(f+ - f-)")
    qn, qa, qc = n["charges"][args.scheme], an["charges"][args.scheme], cat["charges"][args.scheme]
    for i, a in enumerate(n["atoms"]):
        fp, fm = qn[i] - qa[i], qc[i] - qn[i]
        print("%d\t%s\t%.4f\t%.4f\t%.4f\t%.4f\t%.4f" % (i + 1, a[0], qn[i], fp, fm, (fp + fm) / 2.0, fp - fm))
    return 0


def cmd_nbo(args):
    with open(args.file, errors="replace") as fh:
        text = fh.read()
    i = text.find("Second Order Perturbation Theory Analysis of Fock Matrix in NBO Basis")
    if i < 0:
        sys.exit("no NBO second-order perturbation analysis in %s (Gaussian: pop=nbo or pop=nboread)" % args.file)
    rows = []
    for ln in text[i:].splitlines()[1:]:
        if "Natural Bond Orbitals (Summary)" in ln:
            break
        m = re.match(r"^\s*(\d+\.\s.*?)\s*/\s*(\d+\.\s.*?)\s+(\d+\.\d+)\s+(\d+\.\d+)\s+(\d+\.\d+)\s*$", ln)
        if m:
            donor = re.sub(r"\s+", " ", m.group(1))
            acc = re.sub(r"\s+", " ", m.group(2))
            rows.append((float(m.group(3)), donor, acc, float(m.group(4)), float(m.group(5))))
    rows = [r for r in rows if r[0] >= args.min]
    rows.sort(reverse=True)
    print("E2_kcal\tdonor\tacceptor\tE(j)-E(i)_au\tF(i,j)_au")
    for r in rows[:args.top]:
        print("%.2f\t%s\t%s\t%.2f\t%.3f" % r)
    return 0


def cmd_distort(args):
    ts = qcout.parse(args.ts)
    fts = [qcout.parse(p) for p in args.frag_ts]
    fop = [qcout.parse(p) for p in args.frag_opt]
    if len(fts) != len(fop):
        sys.exit("give the same number of --frag-ts and --frag-opt files, in the same order")
    if sum(len(f["atoms"]) for f in fts) != len(ts["atoms"]):
        sys.exit("fragment atoms do not add up to the atoms of the TS")
    if sum(f["charge"] for f in fts) != ts["charge"]:
        sys.exit("fragment charges do not add up to the charge of the TS")
    dist = [(a["energy"] - b["energy"]) * KCAL for a, b in zip(fts, fop)]
    inter = (ts["energy"] - sum(f["energy"] for f in fts)) * KCAL
    print("fragment\tdistortion_kcal")
    for p, v in zip(args.frag_ts, dist):
        print("%s\t%.2f" % (os.path.basename(p), v))
    print("total distortion\t%.2f" % sum(dist))
    print("interaction\t%.2f" % inter)
    print("dE(TS - separated fragments)\t%.2f" % (sum(dist) + inter))
    return 0


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    sub = ap.add_subparsers(dest="cmd", required=True)
    a = sub.add_parser("summary")
    a.add_argument("files", nargs="+")
    a.add_argument("--min-bo", type=float, default=0.3)
    a.set_defaults(fn=cmd_summary)
    a = sub.add_parser("table")
    a.add_argument("files", nargs="+")
    a.add_argument("--scheme", default="hirshfeld")
    a.add_argument("--pairs")
    a.set_defaults(fn=cmd_table)
    a = sub.add_parser("fukui")
    a.add_argument("neutral")
    a.add_argument("anion")
    a.add_argument("cation")
    a.add_argument("--scheme", default="hirshfeld")
    a.set_defaults(fn=cmd_fukui)
    a = sub.add_parser("nbo")
    a.add_argument("file")
    a.add_argument("--top", type=int, default=15)
    a.add_argument("--min", type=float, default=2.0)
    a.set_defaults(fn=cmd_nbo)
    a = sub.add_parser("distort")
    a.add_argument("--ts", required=True)
    a.add_argument("--frag-ts", nargs="+", required=True)
    a.add_argument("--frag-opt", nargs="+", required=True)
    a.set_defaults(fn=cmd_distort)
    args = ap.parse_args()
    sys.exit(args.fn(args))


if __name__ == "__main__":
    main()
