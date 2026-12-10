#!/usr/bin/env python3
"""Free-energy table from ORCA 6 / Gaussian 16 frequency outputs (standard library only).

  thermo.py STATES.tsv [--temp K] [--conc M] [--cut CM] [--state NAME=EXPR ...]
            [--ref NAME] [--barrier TS:R ...] [-o table.tsv]

STATES.tsv: one species per line, columns separated by tabs or blanks, '#' starts a comment.
  name  freq_output  [sp_output  [solv_gas_output  solv_smd_output]]  [sigma=N] [conc=M]
Use '-' for a column that is not used. sigma= overrides the rotational symmetry number,
conc= the standard-state concentration of that species (e.g. conc=55.3 for water as solvent).

  G = E + Gcorr
  E     = energy of sp_output (or of freq_output when sp_output is '-')
          + [E(solv_smd_output) - E(solv_gas_output)]   when both are given
  Gcorr = ZPE + thermal terms - T*S from the frequencies of freq_output.
          Vibrational entropy: quasi-RRHO of Grimme (cut-off --cut, default 100 cm-1,
          free rotor with Bav = 1e-44 kg m2; --cut 0 gives the plain harmonic oscillator).
          Imaginary modes are left out.
          --conc M converts the standard state from 1 atm to M mol/L (adds RT ln(M*R*T/P)).

The same formulas are applied to both programs, so the numbers do not depend on
each program's own defaults (ORCA: quasi-RRHO, Gaussian: harmonic oscillator).
Each species is first recomputed in the program's own convention and compared with
the Gibbs energy the program printed ("check" column, hartree).

States: without --state every species is a state. With --state the states are only
the ones it names, so name each species that should stay in the table (--state "P=p"):
  --state "R=a+b"        sum of species (separated reactants)
  --state "TS=ts1|ts2"   Boltzmann ensemble of conformers: G = -RT ln sum exp(-Gi/RT)
--barrier TS:R prints the Eyring rate constant with and without the Wigner factor.
"""
import argparse
import math
import os
import sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import qcout  # noqa: E402

# CODATA 2018
H = 6.62607015e-34       # J s
KB = 1.380649e-23        # J/K
C = 2.99792458e10        # cm/s
NA = 6.02214076e23
R = KB * NA              # J/(mol K)
AMU = 1.66053906660e-27  # kg
ATM = 101325.0           # Pa
EH = 4.3597447222071e-18 * NA   # J/mol per hartree
KCAL = EH / 4184.0              # kcal/mol per hartree
BAV = 1.0e-44            # kg m2, Grimme's average moment of inertia


def corrections(freqs, rot_cm, linear, sigma, mass, mult, natoms, T, P_atm, cut, conc=None, bav=BAV):
    """-> dict of ZPE, Ecorr, Hcorr, TS, Gcorr (hartree) and the entropy terms (J/mol/K)."""
    RT = R * T
    P = P_atm * ATM
    real = [f for f in freqs if f > 0.0]
    # translation
    q = (2.0 * math.pi * mass * AMU * KB * T / H ** 2) ** 1.5 * KB * T / P
    s_tr = R * (math.log(q) + 2.5)
    e_tr = 1.5 * RT
    # rotation
    if natoms == 1 or not rot_cm:
        s_rot = e_rot = 0.0
    else:
        theta = [H * C * b / KB for b in rot_cm if b > 1e-8]
        if linear or len(theta) < 3:
            s_rot = R * (math.log(T / (sigma * theta[-1])) + 1.0)
            e_rot = RT
        else:
            s_rot = R * (math.log(math.sqrt(math.pi) / sigma * T ** 1.5 /
                                  math.sqrt(theta[0] * theta[1] * theta[2])) + 1.5)
            e_rot = 1.5 * RT
    # vibration
    zpe = e_vib = s_vib = 0.0
    for f in real:
        x = H * C * f / (KB * T)
        zpe += 0.5 * R * T * x
        e_vib += RT * x / math.expm1(x)
        s_ho = R * (x / math.expm1(x) - math.log(-math.expm1(-x)))
        if cut and cut > 0.0:
            mu = H / (8.0 * math.pi ** 2 * C * f)
            mu = mu * bav / (mu + bav)
            s_fr = R * (0.5 + math.log(math.sqrt(8.0 * math.pi ** 3 * mu * KB * T / H ** 2)))
            w = 1.0 / (1.0 + (cut / f) ** 4)
            s_vib += w * s_ho + (1.0 - w) * s_fr
        else:
            s_vib += s_ho
    s_el = R * math.log(mult)
    S = s_tr + s_rot + s_vib + s_el
    ecorr = zpe + e_vib + e_rot + e_tr
    hcorr = ecorr + RT
    gcorr = hcorr - T * S
    std = 0.0
    if conc:
        std = RT * math.log(conc * 1000.0 * RT / P)   # mol/L -> mol/m3
        gcorr += std
    return {"ZPE": zpe / EH, "Ecorr": ecorr / EH, "Hcorr": hcorr / EH, "TS": T * S / EH,
            "Gcorr": gcorr / EH, "std": std / EH,
            "S_tr": s_tr, "S_rot": s_rot, "S_vib": s_vib, "S_el": s_el}


def load_species(path_tsv):
    base = os.path.dirname(os.path.abspath(path_tsv))
    species, order = {}, []
    with open(path_tsv) as fh:
        for ln in fh:
            ln = ln.split("#", 1)[0].strip()
            if not ln:
                continue
            tok = ln.split()
            opts = dict(t.split("=", 1) for t in tok if "=" in t)
            tok = [t for t in tok if "=" not in t]
            if tok[0].lower() == "name" and len(tok) > 1 and tok[1].lower().startswith("freq"):
                continue
            tok += ["-"] * (5 - len(tok))
            name, freq, sp, sgas, ssmd = tok[:5]
            if name in species:
                sys.exit("duplicate species name: %s" % name)

            def rd(p):
                if p == "-":
                    return None
                p = p if os.path.isabs(p) else os.path.join(base, p)
                d = qcout.parse(p)
                if not d["ok"]:
                    sys.exit("%s did not terminate normally" % p)
                return d
            sp_d = {"name": name, "freq": rd(freq), "sp": rd(sp), "sgas": rd(sgas), "ssmd": rd(ssmd),
                    "sigma": int(opts["sigma"]) if "sigma" in opts else None,
                    "conc": float(opts["conc"]) if "conc" in opts else None}
            if sp_d["freq"] is None:
                sys.exit("%s: a frequency output is required" % name)
            if (sp_d["sgas"] is None) != (sp_d["ssmd"] is None):
                sys.exit("%s: give both solv_gas_output and solv_smd_output, or neither" % name)
            species[name] = sp_d
            order.append(name)
    return species, order


def evaluate(sp, T, conc, cut):
    f = sp["freq"]
    th = f["thermo"]
    if not th or th.get("mass") is None:
        sys.exit("%s: no thermochemistry block in %s (was it a frequency job?)" % (sp["name"], f["path"]))
    natoms = len(f["atoms"])
    sigma = sp["sigma"] or th.get("sigma") or 1
    args = dict(freqs=f["freqs"], rot_cm=th.get("rot_cm"), linear=th.get("linear"), sigma=sigma,
                mass=th["mass"], mult=f["mult"] or 1, natoms=natoms)
    # 1) the program's own convention, to verify the parsing and the formulas
    own_cut = th.get("qrrho_cut") or 0.0
    own_bav = BAV
    rot = [b for b in (th.get("rot_cm") or []) if b > 1e-8]
    if f["program"] == "orca" and rot:
        # ORCA's free rotor uses the mean moment of inertia of the molecule, not Grimme's 1e-44 kg m2
        own_bav = sum(H / (8.0 * math.pi ** 2 * C * b) for b in rot) / len(rot)
    own = corrections(T=th["T"], P_atm=th["P_atm"], cut=own_cut, conc=None, bav=own_bav,
                      **dict(args, sigma=th.get("sigma") or 1))
    check = None
    if th.get("G") is not None and th.get("E_el") is not None:
        check = (th["E_el"] + own["Gcorr"]) - th["G"]
    # 2) the requested convention
    c = corrections(T=T or th["T"], P_atm=th["P_atm"], cut=cut, conc=sp["conc"] or conc, **args)
    e = (sp["sp"] or f)["energy"] if sp["sp"] else th["E_el"]
    dsolv = 0.0
    if sp["ssmd"]:
        dsolv = sp["ssmd"]["energy"] - sp["sgas"]["energy"]
    e_final = e + dsolv
    low = sorted(f["freqs"])[:2]
    return {"name": sp["name"], "E_freq": th["E_el"], "E": e_final, "dsolv": dsolv,
            "ZPE": c["ZPE"], "Hcorr": c["Hcorr"], "Gcorr": c["Gcorr"], "TS": c["TS"],
            "H": e_final + c["Hcorr"], "G": e_final + c["Gcorr"], "E0": e_final + c["ZPE"],
            "nimag": f["nimag"], "low": low, "sigma": sigma, "check": check,
            "T": T or th["T"], "program": f["program"], "charge": f["charge"],
            "formula": formula(f["atoms"]), "imag": min(f["freqs"]) if f["nimag"] else None}


def formula(atoms):
    cnt = {}
    for a in atoms:
        cnt[a[0]] = cnt.get(a[0], 0) + 1
    return cnt


def add_formula(a, b):
    out = dict(a)
    for k, v in b.items():
        out[k] = out.get(k, 0) + v
    return out


def build_state(expr, vals, T):
    """expr: 'a+b' sums, 'a|b' Boltzmann ensembles."""
    RT = R * T / EH
    tot = {"E": 0.0, "E0": 0.0, "H": 0.0, "G": 0.0, "charge": 0, "formula": {}, "members": [],
           "nimag": [], "imag": None, "nterms": 0}
    for term in expr.split("+"):
        names = [n.strip() for n in term.split("|")]
        for n in names:
            if n not in vals:
                sys.exit("unknown species in state expression: %s" % n)
        ms = [vals[n] for n in names]
        g0 = min(m["G"] for m in ms)
        ws = [math.exp(-(m["G"] - g0) / RT) for m in ms]
        z = sum(ws)
        ws = [w / z for w in ws]
        tot["G"] += g0 - RT * math.log(z)
        for key in ("E", "E0", "H"):
            tot[key] += sum(w * m[key] for w, m in zip(ws, ms))
        f0 = ms[0]["formula"]
        for m in ms[1:]:
            if m["formula"] != f0 or m["charge"] != ms[0]["charge"]:
                sys.exit("ensemble members differ in atoms or charge: %s" % term)
        tot["charge"] += ms[0]["charge"] or 0
        tot["formula"] = add_formula(tot["formula"], f0)
        tot["members"] += [(m["name"], w) for m, w in zip(ms, ws)]
        tot["nimag"] += [m["nimag"] for m in ms]
        best = min(ms, key=lambda m: m["G"])
        if best["imag"] is not None:
            tot["imag"] = best["imag"]
        tot["nterms"] += 1
    return tot


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("states")
    ap.add_argument("--temp", type=float, help="temperature in K (default: that of the frequency job)")
    ap.add_argument("--conc", type=float, help="standard-state concentration in mol/L (default: 1 atm ideal gas)")
    ap.add_argument("--cut", type=float, default=100.0, help="quasi-RRHO cut-off in cm-1 (0 = harmonic)")
    ap.add_argument("--state", action="append", default=[], metavar="NAME=EXPR")
    ap.add_argument("--ref", help="state used as the zero of the relative energies (default: first state)")
    ap.add_argument("--barrier", action="append", default=[], metavar="TS:R")
    ap.add_argument("-o", "--output", help="also write the tables to this file")
    args = ap.parse_args()

    species, order = load_species(args.states)
    vals = {n: evaluate(species[n], args.temp, args.conc, args.cut) for n in order}
    T = vals[order[0]]["T"]
    if any(abs(v["T"] - T) > 1e-6 for v in vals.values()):
        sys.exit("frequency jobs were run at different temperatures; give --temp")

    out = []
    w = out.append
    w("# T = %.2f K; standard state: %s; vibrational entropy: %s" % (
        T, "%g mol/L" % args.conc if args.conc else "1 atm ideal gas",
        "quasi-RRHO (Grimme), cut-off %g cm-1" % args.cut if args.cut > 0 else "harmonic oscillator"))
    w("# species (hartree)")
    w("name\tprogram\tE\tdE_solv\tZPE\tHcorr\tGcorr\tG\tn_imag\tlowest_cm-1\tsigma\tcheck")
    worst = 0.0
    for n in order:
        v = vals[n]
        chk = "" if v["check"] is None else "%.1e" % v["check"]
        if v["check"] is not None:
            worst = max(worst, abs(v["check"]))
        w("%s\t%s\t%.8f\t%.8f\t%.6f\t%.6f\t%.6f\t%.8f\t%d\t%s\t%d\t%s" % (
            n, v["program"], v["E"], v["dsolv"], v["ZPE"], v["Hcorr"], v["Gcorr"], v["G"], v["nimag"],
            " ".join("%.1f" % f for f in v["low"]), v["sigma"], chk))
    if worst > 5e-6:
        w("# WARNING: recomputed Gibbs energy differs from the program's by up to %.1e Eh; "
          "check symmetry number, linearity and the parsed frequencies" % worst)
    progs = sorted(set(v["program"] for v in vals.values()))
    if len(progs) > 1:
        w("# WARNING: frequency jobs come from different programs (%s); do not mix them in one profile"
          % ", ".join(progs))

    states = []
    if args.state:
        for s in args.state:
            if "=" not in s:
                sys.exit("--state needs NAME=EXPR: %s" % s)
            name, expr = s.split("=", 1)
            states.append((name.strip(), expr.strip(), build_state(expr, vals, T)))
    else:
        states = [(n, n, build_state(n, vals, T)) for n in order]
    sdict = {n: st for n, _, st in states}
    ref = args.ref or states[0][0]
    if ref not in sdict:
        sys.exit("unknown --ref state: %s" % ref)
    r = sdict[ref]
    w("# states, relative to %s (kcal/mol)" % ref)
    w("state\texpression\tdE\tdE+ZPE\tdH\tdG\tG_Eh\tn_imag\tnote")
    for name, expr, st in states:
        note = []
        if st["formula"] != r["formula"]:
            note.append("ATOMS DIFFER FROM %s" % ref)
        if st["charge"] != r["charge"]:
            note.append("CHARGE DIFFERS FROM %s" % ref)
        if any(wt < 0.999 for _, wt in st["members"]) and "|" in expr:
            note.append("weights " + " ".join("%s=%.2f" % m for m in st["members"]))
        w("%s\t%s\t%.2f\t%.2f\t%.2f\t%.2f\t%.8f\t%s\t%s" % (
            name, expr, (st["E"] - r["E"]) * KCAL, (st["E0"] - r["E0"]) * KCAL,
            (st["H"] - r["H"]) * KCAL, (st["G"] - r["G"]) * KCAL, st["G"],
            ",".join(str(x) for x in st["nimag"]), "; ".join(note)))

    for b in args.barrier:
        try:
            ts, rs = b.split(":")
            st, sr = sdict[ts], sdict[rs]
        except (ValueError, KeyError):
            sys.exit("--barrier needs TS:R with state names: %s" % b)
        dg = st["G"] - sr["G"]
        k = KB * T / H * math.exp(-dg * EH / (R * T))
        unit = "s-1" if sr["nterms"] == 1 else "(mol/L)^-%d s-1" % (sr["nterms"] - 1)
        line = "# barrier %s <- %s: dG = %.2f kcal/mol, k(Eyring) = %.3e %s" % (ts, rs, dg * KCAL, k, unit)
        if st["imag"] is not None:
            kappa = 1.0 + (H * C * abs(st["imag"]) / (KB * T)) ** 2 / 24.0
            line += "; Wigner factor %.2f (imaginary mode %.0f cm-1), k = %.3e" % (kappa, st["imag"], k * kappa)
        if sr["nterms"] > 1 and not args.conc:
            line += "; WARNING: standard state is 1 atm, give --conc 1 for a rate constant in mol/L units"
        w(line)

    text = "\n".join(out) + "\n"
    sys.stdout.write(text)
    if args.output:
        with open(args.output, "w") as fh:
            fh.write(text)


if __name__ == "__main__":
    main()
