#!/usr/bin/env python3
"""Read ORCA 6 and Gaussian 16 output files (standard library only).

As a library:  parse(path) -> dict
As a command:
  qcout.py check FILE...        one line per file: termination, energy, imaginary modes
  qcout.py xyz FILE [-o X.xyz]  final geometry as XYZ
  qcout.py irc FILE [--prefix P]  Gaussian IRC: path table, endpoints as XYZ
  qcout.py split ENSEMBLE.xyz [--prefix P] [--ewin KCAL] [--max N]
                                one XYZ per structure of a CREST ensemble (multi-XYZ)

Energies are in hartree, frequencies in cm-1 (negative = imaginary),
coordinates in angstrom.
"""
import argparse
import re
import sys

SYMBOLS = (
    "X H He Li Be B C N O F Ne Na Mg Al Si P S Cl Ar K Ca Sc Ti V Cr Mn Fe Co Ni Cu Zn "
    "Ga Ge As Se Br Kr Rb Sr Y Zr Nb Mo Tc Ru Rh Pd Ag Cd In Sn Sb Te I Xe Cs Ba La Ce "
    "Pr Nd Pm Sm Eu Gd Tb Dy Ho Er Tm Yb Lu Hf Ta W Re Os Ir Pt Au Hg Tl Pb Bi Po At Rn"
).split()
ZNUM = {s: i for i, s in enumerate(SYMBOLS)}
GHZ_TO_CM = 1.0e9 / 2.99792458e10


def _last(pattern, text, flags=0):
    m = None
    for m in re.finditer(pattern, text, flags):
        pass
    return m


def _float(s):
    return float(s.replace("D", "E"))


def detect(text):
    head = text[:20000]
    if "O   R   C   A" in head:
        return "orca"
    if "Entering Gaussian System" in head or "Gaussian, Inc." in head:
        return "g16"
    raise ValueError("not an ORCA or Gaussian output")


# ---------------------------------------------------------------- ORCA

def _orca_block(text, title):
    """Lines of the last block that starts with `title` and ends at a blank line."""
    i = text.rfind(title)
    if i < 0:
        return []
    lines = text[i:].splitlines()[1:]
    out, started = [], False
    for ln in lines:
        if not ln.strip() or set(ln.strip()) <= set("-="):
            if started:
                break
            continue
        started = True
        out.append(ln)
    return out


def _orca_orbitals(text):
    i = text.rfind("ORBITAL ENERGIES")
    if i < 0:
        return None
    spins, cur = {}, None
    for ln in text[i:].splitlines()[1:]:
        s = ln.strip()
        if s.startswith("SPIN UP"):
            cur = spins.setdefault("alpha", [])
        elif s.startswith("SPIN DOWN"):
            cur = spins.setdefault("beta", [])
        elif re.match(r"\d+\s+[\d.]+\s+-?[\d.]+\s+-?[\d.]+$", s):
            if cur is None:
                cur = spins.setdefault("alpha", [])
            p = s.split()
            cur.append((float(p[1]), float(p[2])))
        elif s.startswith("*") or "POPULATION ANALYSIS" in s or s.startswith("Total SCF time"):
            if spins and cur:
                break
    return spins or None


def _orca_charges(text, title, ncol_spin=False):
    """`  0 C :   -0.123456` or `  0 C :   -0.12  0.98` (charge, spin)."""
    i = text.rfind(title)
    if i < 0:
        return None, None
    q, s = [], []
    for ln in text[i:].splitlines()[2:]:
        m = re.match(r"\s*\d+\s+[A-Za-z]+\s*:\s+(-?[\d.]+)(?:\s+(-?[\d.]+))?\s*$", ln)
        if not m:
            break
        q.append(float(m.group(1)))
        if m.group(2) is not None:
            s.append(float(m.group(2)))
    return (q or None), (s or None)


def _orca_table_charges(text, title):
    """HIRSHFELD (`0 C  charge  spin`) and MBIS (`0 C  charge  population  spin`) tables."""
    i = text.rfind(title)
    if i < 0:
        return None, None
    q, s, started = [], [], False
    for ln in text[i:].splitlines()[1:]:
        m = re.match(r"\s*\d+\s+[A-Za-z]+((?:\s+-?\d+\.\d+)+)\s*$", ln)
        if m:
            started = True
            v = [float(x) for x in m.group(1).split()]
            q.append(v[0])       # columns: charge, [population,] spin
            if len(v) > 1:
                s.append(v[-1])
        elif started:
            break
    return (q or None), (s or None)


def parse_orca(text):
    d = {"program": "orca", "ok": "ORCA TERMINATED NORMALLY" in text}
    # An optimisation that stops at the cycle limit still prints "ORCA TERMINATED NORMALLY",
    # and the only frequency table of such an OptTS job is the one of the starting structure.
    d["opt_unconverged"] = "The optimization did not converge" in text
    if d["opt_unconverged"]:
        d["ok"] = False
    m = re.search(r"Program Version (\S+)", text)
    d["version"] = m.group(1) if m else None
    m = re.search(r"Total Charge\s+Charge\s+\.+\s+(-?\d+)", text)
    d["charge"] = int(m.group(1)) if m else None
    m = re.search(r"Multiplicity\s+Mult\s+\.+\s+(\d+)", text)
    d["mult"] = int(m.group(1)) if m else None

    atoms = []
    for ln in _orca_block(text, "CARTESIAN COORDINATES (ANGSTROEM)"):
        p = ln.split()
        if len(p) != 4:
            break
        atoms.append((p[0], float(p[1]), float(p[2]), float(p[3])))
    d["atoms"] = atoms

    m = _last(r"FINAL SINGLE POINT ENERGY\s+(-?\d+\.\d+)", text)
    d["energy"] = float(m.group(1)) if m else None

    # frequencies: the block lists all 3N modes, the first 5 or 6 are zero
    freqs = []
    i = text.rfind("VIBRATIONAL FREQUENCIES")
    if i >= 0:
        allf = [float(x) for x in re.findall(r"^\s*\d+:\s+(-?\d+\.\d+) cm\*\*-1", text[i:i + 400000], re.M)]
        n = 3 * len(atoms) if atoms else len(allf)
        allf = allf[:n]
        ntr = 0
        for f in allf[:6]:
            if abs(f) < 1e-6:
                ntr += 1
        freqs = allf[ntr:]
    d["freqs"] = freqs

    th = {}
    i = text.rfind("THERMOCHEMISTRY AT")
    if i >= 0:
        t = text[i:]
        def g(pat, conv=float):
            mm = re.search(pat, t)
            return conv(mm.group(1)) if mm else None
        th["T"] = g(r"Temperature\s+\.\.\.\s+([\d.]+)\s*K")
        th["P_atm"] = g(r"Pressure\s+\.\.\.\s+([\d.]+)\s*atm")
        th["mass"] = g(r"Total Mass\s+\.\.\.\s+([\d.]+)\s*AMU")
        masses = [float(x) for x in re.findall(
            r"^\s*\d+\s+[A-Za-z]+\s+[\d.]+\s+\d+\s+([\d.]+)\s+-?[\d.]+\s+-?[\d.]+\s+-?[\d.]+\s*$",
            text[text.rfind("CARTESIAN COORDINATES (A.U.)"):].split("INTERNAL COORDINATES")[0], re.M)]
        if masses and len(masses) == len(atoms) and th["mass"] and abs(sum(masses) - th["mass"]) < 0.02:
            th["mass"] = sum(masses)
        th["linear"] = "recognized as being linear" in t
        th["sigma"] = g(r"Symmetry Number:\s+(\d+)", int)
        mm = re.search(r"Rotational constants in cm-1:\s+(-?[\d.]+)\s+(-?[\d.]+)\s+(-?[\d.]+)", t)
        th["rot_cm"] = [float(x) for x in mm.groups()] if mm else None
        th["E_el"] = g(r"Electronic energy\s+\.\.\.\s+(-?\d+\.\d+) Eh")
        th["ZPE"] = g(r"Zero point energy\s+\.\.\.\s+(-?\d+\.\d+) Eh")
        th["H"] = g(r"Total Enthalpy\s+\.\.\.\s+(-?\d+\.\d+) Eh")
        th["TS"] = g(r"Final entropy term\s+\.\.\.\s+(-?\d+\.\d+) Eh")
        th["TS_vib"] = g(r"Vibrational entropy\s+\.\.\.\s+(-?\d+\.\d+) Eh")
        th["G"] = g(r"Final Gibbs free energy\s+\.\.\.\s+(-?\d+\.\d+) Eh")
        th["qrrho_cut"] = g(r"reference frequency of\s+([\d.]+) cm-1")
    d["thermo"] = th or None

    d["orbitals"] = _orca_orbitals(text)
    charges, spins = {}, {}
    for key, title in (("mulliken", "MULLIKEN ATOMIC CHARGES"), ("loewdin", "LOEWDIN ATOMIC CHARGES")):
        q, s = _orca_charges(text, title)
        if q:
            charges[key] = q
        if s:
            spins[key] = s
    for key, title in (("hirshfeld", "HIRSHFELD ANALYSIS"), ("mbis", "MBIS ANALYSIS")):
        q, s = _orca_table_charges(text, title)
        if q:
            charges[key] = q
        if s and any(abs(x) > 1e-9 for x in s):
            spins[key] = s
    i = text.rfind("CHELPG Charges")
    if i >= 0:
        q = [float(x) for x in re.findall(r"^\s*\d+\s+[A-Za-z]+\s*:\s+(-?\d+\.\d+)", text[i:i + 100000].split("Total charge")[0], re.M)]
        if q:
            charges["chelpg"] = q
    d["charges"], d["spins"] = charges, spins

    bo = {}
    i = text.rfind("Mayer bond orders larger than")
    if i >= 0:
        for ln in text[i:].splitlines()[1:]:
            found = re.findall(r"B\(\s*(\d+)-\S+\s*,\s*(\d+)-\S+\s*\)\s*:\s+(-?[\d.]+)", ln)
            if not found:
                break
            for a, b, v in found:
                bo[(int(a) + 1, int(b) + 1)] = float(v)
    d["bond_orders"] = {"mayer": bo} if bo else {}

    m = _last(r"Expectation value of <S\*\*2>\s+:\s+(-?[\d.]+)", text)
    d["S2"] = float(m.group(1)) if m else None
    m = _last(r"Magnitude \(Debye\)\s+:\s+(-?[\d.]+)", text)
    d["dipole_D"] = float(m.group(1)) if m else None
    m = _last(r"SMD CDS \(Gcds\)\s+:\s+(-?[\d.]+)", text)
    d["smd_cds_Eh"] = float(m.group(1)) if m else None
    d["solvent"] = None
    m = re.search(r"Solvent:\s+\.\.\.\s+(\S+)", text)
    if m:
        d["solvent"] = m.group(1)
    unstable = "stability analysis indicates that the wavefunction is unstable" in text
    stable = "stability analysis shows that the wavefunction is stable" in text
    if unstable:
        d["stability"] = "instability found%s" % (", reoptimised to a stable one" if stable else "")
    elif stable:
        d["stability"] = "stable"
    return d


# ------------------------------------------------------------- Gaussian

def _g16_geoms(text, title):
    out = []
    for m in re.finditer(re.escape(title) + r":\s*\n\s*-+\n.*\n.*\n\s*-+\n", text):
        atoms = []
        for ln in text[m.end():].splitlines():
            p = ln.split()
            if len(p) != 6:
                break
            atoms.append((SYMBOLS[int(p[1])], float(p[3]), float(p[4]), float(p[5])))
        out.append(atoms)
    return out


def _g16_eigs(text):
    """Last set of orbital eigenvalue lines -> {'alpha': [(occ, e)], 'beta': [...]}"""
    pat = re.compile(r"^ (Alpha|Beta) +(occ\.|virt\.) eigenvalues --(.*)$", re.M)
    ms = list(pat.finditer(text))
    if not ms:
        return None
    # the last contiguous run of lines
    end = len(ms) - 1
    start = end
    while start > 0 and ms[start].start() - ms[start - 1].end() <= 1:
        start -= 1
    spins = {}
    for m in ms[start:end + 1]:
        key = m.group(1).lower()
        occ = 1.0 if m.group(2).startswith("occ") else 0.0
        body = m.group(3)[1:]  # one blank, then 10-character fields
        vals = [body[k:k + 10] for k in range(0, len(body), 10)]
        for v in vals:
            if v.strip():
                spins.setdefault(key, []).append((occ, float(v)))
    if "beta" not in spins:
        spins["alpha"] = [(2.0 * o, e) for o, e in spins["alpha"]]
    return spins


def _g16_column(text, title, col=2, stop="Sum of"):
    i = text.rfind(title)
    if i < 0:
        return None
    vals = []
    for ln in text[i:].splitlines()[2:]:
        if ln.strip().startswith(stop) or not ln.strip():
            break
        p = ln.split()
        try:
            vals.append(float(p[col]))
        except (IndexError, ValueError):
            break
    return vals or None


def _g16_wiberg(text, natoms):
    i = text.rfind("Wiberg bond index matrix in the NAO basis")
    if i < 0 or not natoms:
        return {}
    bo = {}
    cols = []
    for ln in text[i:].splitlines()[1:]:
        s = ln.strip()
        if s.startswith("Wiberg bond index, Totals") or s.startswith("Atom-atom overlap"):
            break
        if s.startswith("Atom"):
            cols = [int(x) for x in s.split()[1:]]
            continue
        m = re.match(r"\s*(\d+)\.\s+\S+\s+(.*)$", ln)
        if m and cols:
            r = int(m.group(1))
            vals = m.group(2).split()
            for c, v in zip(cols, vals):
                if c > r:
                    bo[(r, c)] = float(v)
    return bo


def parse_g16(text):
    tail = text.rstrip().splitlines()[-1] if text.strip() else ""
    d = {"program": "g16", "ok": "Normal termination" in tail}
    m = re.search(r"Gaussian 16:\s+(\S+)", text)
    d["version"] = m.group(1) if m else None
    m = re.search(r"Charge =\s*(-?\d+) Multiplicity =\s*(\d+)", text)
    d["charge"] = int(m.group(1)) if m else None
    d["mult"] = int(m.group(2)) if m else None

    geoms = _g16_geoms(text, "Standard orientation") or _g16_geoms(text, "Input orientation")
    d["atoms"] = geoms[-1] if geoms else []

    m = _last(r"SCF Done:\s+E\((\S+)\)\s+=\s+(-?\d+\.\d+)", text)
    d["energy"] = float(m.group(2)) if m else None
    d["method_tag"] = m.group(1) if m else None

    i = text.rfind("Harmonic frequencies (cm**-1)")
    freqs = []
    if i >= 0:
        for ln in re.findall(r"^ Frequencies --(.*)$", text[i:], re.M):
            freqs += [float(x) for x in ln.split()]
    d["freqs"] = freqs

    th = {}
    i = text.rfind("- Thermochemistry -")
    if i >= 0:
        t = text[i:]
        def g(pat, conv=float):
            mm = re.search(pat, t)
            return conv(mm.group(1)) if mm else None
        th["T"] = g(r"Temperature\s+([\d.]+) Kelvin")
        th["P_atm"] = g(r"Pressure\s+([\d.]+) Atm")
        th["mass"] = g(r"Molecular mass:\s+([\d.]+) amu")
        th["sigma"] = g(r"Rotational symmetry number\s+(\d+)", int)
        th["linear"] = bool(re.search(r"Rotational temperature \(Kelvin\)", t))
        # 7-decimal rotational constants are printed before the thermochemistry block
        mm = _last(r"Rotational constants \(GHZ\):\s+(\S+)\s+(\S+)\s+(\S+)", text[:i])
        if mm:
            th["rot_cm"] = [float(x) * GHZ_TO_CM for x in mm.groups()]
        else:
            th["rot_cm"] = None
        th["E_el"] = d["energy"]
        th["ZPE"] = g(r"Zero-point correction=\s+(-?\d+\.\d+)")
        hc = g(r"Thermal correction to Enthalpy=\s+(-?\d+\.\d+)")
        gc = g(r"Thermal correction to Gibbs Free Energy=\s+(-?\d+\.\d+)")
        th["H"] = g(r"Sum of electronic and thermal Enthalpies=\s+(-?\d+\.\d+)")
        th["G"] = g(r"Sum of electronic and thermal Free Energies=\s+(-?\d+\.\d+)")
        th["Hcorr"], th["Gcorr"] = hc, gc
        if th["E_el"] is None and th["G"] is not None and gc is not None:
            th["E_el"] = th["G"] - gc
        th["TS"] = (hc - gc) if hc is not None and gc is not None else None
        th["qrrho_cut"] = None
    d["thermo"] = th or None

    d["orbitals"] = _g16_eigs(text)
    charges, spins = {}, {}
    i = max(text.rfind("Mulliken charges:"), text.rfind("Mulliken charges and spin densities:"))
    if i >= 0:
        q, s = [], []
        for ln in text[i:].splitlines()[2:]:
            p = ln.split()
            if len(p) < 3 or not p[0].isdigit():
                break
            q.append(float(p[2]))
            if len(p) > 3:
                s.append(float(p[3]))
        if q:
            charges["mulliken"] = q
        if s:
            spins["mulliken"] = s
    i = text.rfind("Hirshfeld charges, spin densities, dipoles, and CM5 charges")
    if i >= 0:
        qh, sh, qc = [], [], []
        for ln in text[i:].splitlines()[2:]:
            p = ln.split()
            if len(p) < 8 or not p[0].isdigit():
                break
            qh.append(float(p[2])); sh.append(float(p[3])); qc.append(float(p[7]))
        if qh:
            charges["hirshfeld"], charges["cm5"] = qh, qc
            if any(abs(x) > 1e-9 for x in sh):
                spins["hirshfeld"] = sh
    i = text.find("Summary of Natural Population Analysis")
    if i >= 0:
        q, started = [], False
        for ln in text[i:].splitlines()[1:]:
            m = re.match(r"\s*([A-Z][a-z]?)\s+(\d+)\s+(-?\d+\.\d+)\s+(-?\d+\.\d+)\s+(-?\d+\.\d+)", ln)
            if m:
                started = True
                q.append(float(m.group(3)))
            elif started:
                break
        if q:
            charges["npa"] = q
    d["charges"], d["spins"] = charges, spins
    bo = _g16_wiberg(text, len(d["atoms"]))
    d["bond_orders"] = {"wiberg": bo} if bo else {}

    m = _last(r"S\*\*2 before annihilation\s+(-?[\d.]+),\s+after\s+(-?[\d.]+)", text)
    d["S2"] = float(m.group(1)) if m else None
    m = _last(r"Tot=\s+(-?[\d.]+)\s*$", text, re.M)
    d["dipole_D"] = float(m.group(1)) if m else None
    m = _last(r"SMD-CDS \(non-electrostatic\) energy\s+\(kcal/mol\)\s+=\s+(-?[\d.]+)", text)
    d["smd_cds_Eh"] = float(m.group(1)) / 627.509474 if m else None
    m = re.search(r"Solvent\s+:\s+(\S+?),", text)
    d["solvent"] = m.group(1) if m else None
    found = re.findall(r"The wavefunction has an? (.*?) instability", text)
    stable = "The wavefunction is stable under the perturbations considered" in text
    if found:
        d["stability"] = "%s instability found%s" % (found[0], ", reoptimised to a stable one" if stable else "")
    elif stable:
        d["stability"] = "stable"
    return d


def parse(path):
    with open(path, errors="replace") as f:
        text = f.read()
    prog = detect(text)
    d = parse_orca(text) if prog == "orca" else parse_g16(text)
    d["path"] = path
    d["nimag"] = sum(1 for f in d["freqs"] if f < 0)
    return d


def _orca_modes(text, natoms, nvib):
    i = text.rfind("NORMAL MODES\n")
    if i < 0:
        return []
    n3 = 3 * natoms
    cols = {}
    current = None
    started = False
    for ln in text[i:].splitlines()[2:]:
        p = ln.split()
        if p and all(re.fullmatch(r"\d+", x) for x in p):
            current = [int(x) for x in p]
            started = True
            continue
        if started and current and len(p) == len(current) + 1 and re.fullmatch(r"\d+", p[0]):
            for c, v in zip(current, p[1:]):
                cols.setdefault(c, []).append(float(v))
            continue
        if started and p:
            break
    modes = []
    for c in range(n3 - nvib, n3):
        v = cols.get(c, [])
        if len(v) != n3:
            return []
        modes.append([(v[3 * k], v[3 * k + 1], v[3 * k + 2]) for k in range(natoms)])
    return modes


def _g16_modes(text, natoms):
    i = text.rfind("Harmonic frequencies (cm**-1)")
    if i < 0:
        return []
    lines = text[i:].splitlines()
    modes = []
    k = 0
    while k < len(lines):
        if lines[k].startswith(" - Thermochemistry -"):
            break
        if lines[k].startswith(" Frequencies --"):
            nf = len(lines[k].split()) - 2
            while k < len(lines) and not lines[k].lstrip().startswith("Atom  AN"):
                k += 1
            block = [[] for _ in range(nf)]
            for ln in lines[k + 1:k + 1 + natoms]:
                v = [float(x) for x in ln.split()[2:]]
                for m in range(nf):
                    block[m].append(tuple(v[3 * m:3 * m + 3]))
            modes += block
            k += natoms
        k += 1
    return modes


def normal_modes(path):
    """-> (atoms, freqs, modes). modes[k][a] = (dx, dy, dz) of atom a in vibration k:
    normalised Cartesian displacements (not mass-weighted), in the frame of `atoms`."""
    with open(path, errors="replace") as f:
        text = f.read()
    d = parse(path)
    n = len(d["atoms"])
    if d["program"] == "orca":
        modes = _orca_modes(text, n, len(d["freqs"]))
    else:
        modes = _g16_modes(text, n)
    if len(modes) != len(d["freqs"]):
        modes = []
    return d["atoms"], d["freqs"], modes


def homo_lumo(d):
    """-> list of (spin, homo_Eh, lumo_Eh)."""
    out = []
    for spin, levels in (d.get("orbitals") or {}).items():
        occ = [e for o, e in levels if o > 0.0]
        vir = [e for o, e in levels if o == 0.0]
        if occ and vir:
            out.append((spin, max(occ), min(vir)))
    return out


def write_xyz(atoms, comment, fh):
    fh.write("%d\n%s\n" % (len(atoms), comment))
    for s, x, y, z in atoms:
        fh.write("%-2s %14.8f %14.8f %14.8f\n" % (s, x, y, z))


# ------------------------------------------------------------------ CLI

def cmd_check(args):
    bad = 0
    print("file\tprogram\tnormal_end\tcharge\tmult\tenergy_Eh\tn_imag\tlowest_freqs_cm-1\tS2\tnote")
    for p in args.files:
        try:
            d = parse(p)
        except (OSError, ValueError) as e:
            print("%s\t-\tERROR\t\t\t\t\t\t\t%s" % (p, e))
            bad += 1
            continue
        low = " ".join("%.1f" % f for f in sorted(d["freqs"])[:3])
        note = []
        if d.get("stability"):
            note.append("wavefunction " + d["stability"])
        if d.get("solvent"):
            note.append("solvent " + d["solvent"])
        if d["S2"] is not None and d["mult"]:
            s = (d["mult"] - 1) / 2.0
            if abs(d["S2"] - s * (s + 1)) > 0.1:
                note.append("spin contamination")
        if d.get("opt_unconverged"):
            note.append("optimisation stopped at the cycle limit; frequencies are not those of the last structure")
        with open(p, errors="replace") as f:
            text = f.read()
        nlimit = text.count("STOPPING IRC RUN")
        if "IRC-IRC-IRC" in text:
            nlimit += text.count("Maximum number of steps reached.")
        if nlimit:
            note.append("IRC stopped at the step limit in %d direction(s)" % nlimit)
        if not d["ok"]:
            bad += 1
        print("%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s" % (
            p, d["program"], "yes" if d["ok"] else "NO", d["charge"], d["mult"],
            "%.8f" % d["energy"] if d["energy"] is not None else "",
            d["nimag"] if d["freqs"] else "", low,
            "%.4f" % d["S2"] if d["S2"] is not None else "", "; ".join(note)))
    return 1 if bad else 0


def cmd_xyz(args):
    d = parse(args.file)
    if not d["atoms"]:
        sys.exit("no geometry found in %s" % args.file)
    fh = open(args.output, "w") if args.output else sys.stdout
    write_xyz(d["atoms"], "%s E=%s" % (args.file, d["energy"]), fh)
    if args.output:
        fh.close()
    return 0


def g16_irc(text):
    """Gaussian IRC -> list of (path, point, energy_Eh, atoms) in output order."""
    pts = []
    geoms = list(re.finditer(r"(?:Input|Standard|Z-Matrix) orientation:\s*\n\s*-+\n.*\n.*\n\s*-+\n", text))
    energies = [(m.start(), float(m.group(1))) for m in re.finditer(r"SCF Done:\s+E\(\S+\)\s+=\s+(-?\d+\.\d+)", text)]
    marks = [(m.start(), int(m.group(1)), int(m.group(2))) for m in
             re.finditer(r"Point Number:\s+(\d+)\s+Path Number:\s+(\d+)", text)]
    chk = re.search(r"Energy From Chk\s*=\s*(-?\d+\.\d+)", text)
    for pos, point, path in marks:
        g = [m for m in geoms if m.start() < pos]
        e = [x for x in energies if x[0] < pos]
        if not g or not e:
            # irc=rcfc: the TS (point 0) is read from the checkpoint and not recomputed
            if point == 0 and chk and not any(q[1] == 0 for q in pts):
                pts.append((path, 0, float(chk.group(1)), []))
            continue
        atoms = []
        for ln in text[g[-1].end():].splitlines():
            p = ln.split()
            if len(p) != 6:
                break
            atoms.append((SYMBOLS[int(p[1])], float(p[3]), float(p[4]), float(p[5])))
        pts.append((path, point, e[-1][1], atoms))
    return pts


def cmd_irc(args):
    with open(args.file, errors="replace") as f:
        text = f.read()
    if detect(text) != "g16":
        sys.exit("ORCA writes <name>_IRC_F.xyz, <name>_IRC_B.xyz and <name>_IRC_Full_trj.xyz itself; "
                 "read the 'IRC PATH SUMMARY' table in the output.")
    pts = g16_irc(text)
    if not pts:
        sys.exit("no IRC points found in %s" % args.file)
    e_ts = [p for p in pts if p[1] == 0]
    e0 = e_ts[0][2] if e_ts else max(p[2] for p in pts)
    print("path\tpoint\tenergy_Eh\trel_kcal")
    for path, point, e, _ in pts:
        print("%d\t%d\t%.8f\t%.2f" % (path, point, e, (e - e0) * 627.509474))
    prefix = args.prefix or re.sub(r"\.(log|out)$", "", args.file)
    for path in sorted(set(p[0] for p in pts)):
        last = [p for p in pts if p[0] == path and p[1] > 0]
        if not last:
            continue
        last = last[-1]
        name = "%s_irc_path%d_end.xyz" % (prefix, path)
        with open(name, "w") as fh:
            write_xyz(last[3], "IRC path %d point %d E=%.8f" % (path, last[1], last[2]), fh)
        print("# wrote %s" % name, file=sys.stderr)
    return 0


def read_multixyz(path):
    """-> list of (comment, atoms); the comment of a CREST ensemble starts with the energy in hartree."""
    with open(path) as fh:
        lines = fh.read().splitlines()
    out, i = [], 0
    while i < len(lines):
        if not lines[i].strip():
            i += 1
            continue
        n = int(lines[i].split()[0])
        atoms = []
        for ln in lines[i + 2:i + 2 + n]:
            p = ln.split()
            atoms.append((p[0], float(p[1]), float(p[2]), float(p[3])))
        out.append((lines[i + 1].strip(), atoms))
        i += 2 + n
    return out


def cmd_split(args):
    frames = read_multixyz(args.file)
    energies = []
    for c, _ in frames:
        try:
            energies.append(float(c.split()[0]))
        except (IndexError, ValueError):
            m = re.search(r"\bE\s+(-?\d+\.\d+)", c)   # ORCA trajectories: "... E -93.249003"
            energies.append(float(m.group(1)) if m else None)
    e0 = min(e for e in energies if e is not None) if any(e is not None for e in energies) else None
    prefix = args.prefix or re.sub(r"\.xyz$", "", args.file)
    n = 0
    print("file\trel_kcal")
    for k, ((c, atoms), e) in enumerate(zip(frames, energies), 1):
        rel = (e - e0) * 627.509474 if e is not None and e0 is not None else None
        if args.ewin is not None and rel is not None and rel > args.ewin:
            continue
        if args.max is not None and n >= args.max:
            break
        name = "%s_%03d.xyz" % (prefix, k)
        with open(name, "w") as fh:
            write_xyz(atoms, c, fh)
        print("%s\t%s" % (name, "%.2f" % rel if rel is not None else ""))
        n += 1
    return 0


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    sub = ap.add_subparsers(dest="cmd", required=True)
    a = sub.add_parser("split", help="one XYZ per structure of a multi-XYZ ensemble")
    a.add_argument("file")
    a.add_argument("--prefix")
    a.add_argument("--ewin", type=float, help="keep structures within this window (kcal/mol)")
    a.add_argument("--max", type=int, help="keep at most this many structures")
    a.set_defaults(fn=cmd_split)
    a = sub.add_parser("check", help="termination, energy and imaginary modes of each file")
    a.add_argument("files", nargs="+")
    a.set_defaults(fn=cmd_check)
    a = sub.add_parser("xyz", help="final geometry as XYZ")
    a.add_argument("file")
    a.add_argument("-o", "--output")
    a.set_defaults(fn=cmd_xyz)
    a = sub.add_parser("irc", help="Gaussian IRC path table and endpoint geometries")
    a.add_argument("file")
    a.add_argument("--prefix")
    a.set_defaults(fn=cmd_irc)
    args = ap.parse_args()
    sys.exit(args.fn(args))


if __name__ == "__main__":
    main()
