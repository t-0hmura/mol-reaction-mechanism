#!/usr/bin/env python3
"""Write ORCA 6 / Gaussian 16 inputs for one step of a reaction-mechanism study.

  qcinput.py {orca,g16} JOB GEOM.xyz -q CHARGE -m MULT [options]

JOB
  opt       minimum: optimisation + frequencies
  ts        transition state: Hessian first, optimisation, frequencies
  irc       intrinsic reaction coordinate from an optimised TS
  sp        single point with the larger basis
  analysis  single point in the geometry basis with charges, bond orders, NBO (Gaussian)
            and cube files (ORCA)
  stab      SCF stability check
  fukui     three single points (N, N+1, N-1 electrons) at the same geometry

Defaults, the same in both programs: M06-2X/6-31G(d,p) for
geometries and frequencies, 6-311++G(d,p) for single points. Use --method M06 for
systems with a metal. Give --solvent at every step: geometries, frequencies and
single points are all run in SMD.
Higher accuracy (ORCA only): --method wB97M-V --basis def2-SVP --sp-basis def2-TZVPP.
Functionals with VV10 (names ending in -V) have no analytic Hessian in ORCA 6.1, so
their frequencies and TS Hessian are numerical. Gaussian 16 has no wB97M-V.
A project decision on the level of theory overrides these: pass --method/--basis.
A different basis on single elements, at every step: --elem-basis Zn=SDD. Gaussian
takes the ECP that belongs to SDD as well; ORCA has no valence basis called SDD.

Standard library only. Writes NAME.inp or NAME.gjf into --outdir (default: cwd).
"""
import argparse
import os
import sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from qcout import ZNUM  # noqa: E402

DEFAULTS = {
    "orca": {"method": "M062X", "basis": "6-31G(d,p)", "sp_basis": "6-311++G(d,p)"},
    "g16": {"method": "M062X", "basis": "6-31G(d,p)", "sp_basis": "6-311++G(d,p)"},
}
# names accepted by both programs after this mapping (checked with ORCA 6.1.1 and G16 C.02)
SOLVENT = {
    "orca": {},
    "g16": {},
}


def ecp_core(z):
    """Core electrons replaced by the def2 ECPs (ORCA numbers only the remaining electrons)."""
    if z <= 36:
        return 0
    if z <= 54:
        return 28
    if z <= 56:
        return 46
    if z <= 71:
        return 28
    return 60


def sdd_core(z):
    """Core electrons replaced by the SDD ECPs of Gaussian (checked for Zn: 10)."""
    for top, core in ((18, 0), (30, 10), (48, 28), (56, 46), (71, 28), (80, 60), (86, 78)):
        if z <= top:
            return core
    sys.exit("no SDD core size for Z=%d" % z)


def elem_basis(spec, atoms):
    """--elem-basis Zn=SDD,Cu=SDD -> {element: basis} for the elements that are in the molecule."""
    out = {}
    for part in (spec or "").split(","):
        if not part.strip():
            continue
        if "=" not in part:
            sys.exit("--elem-basis wants ELEMENT=BASIS, got %s" % part)
        el, name = part.split("=", 1)
        el = el.strip().capitalize()
        if el not in ZNUM:
            sys.exit("--elem-basis: unknown element %s" % el)
        if any(a[0] == el for a in atoms):
            out[el] = name.strip()
    return out


def read_xyz(path):
    with open(path) as fh:
        lines = fh.read().splitlines()
    n = int(lines[0].split()[0])
    atoms = []
    for ln in lines[2:2 + n]:
        p = ln.split()
        sym = p[0].capitalize()
        if sym not in ZNUM:
            sys.exit("unknown element in %s: %s" % (path, p[0]))
        atoms.append((sym, float(p[1]), float(p[2]), float(p[3])))
    if len(atoms) != n:
        sys.exit("%s: header says %d atoms, found %d" % (path, n, len(atoms)))
    return atoms


def pick(atoms, spec):
    idx = []
    for part in spec.split(","):
        if "-" in part:
            a, b = part.split("-")
            idx += range(int(a), int(b) + 1)
        else:
            idx.append(int(part))
    for i in idx:
        if i < 1 or i > len(atoms):
            sys.exit("--atoms index out of range: %d" % i)
    return [atoms[i - 1] for i in idx]


def check_spin(atoms, charge, mult):
    nel = sum(ZNUM[a[0]] for a in atoms) - charge
    if (nel + mult) % 2 == 0:
        sys.exit("charge %d and multiplicity %d do not fit %d electrons" % (charge, mult, nel))
    return nel


def coords(atoms):
    return "\n".join("%-2s %14.8f %14.8f %14.8f" % a for a in atoms)


def is_vv10(method):
    m = method.upper()
    return m.endswith("-V") or m.endswith("-NL") or "VV10" in m


# ---------------------------------------------------------------- ORCA

def orca_input(a, job, atoms, charge, mult, name):
    num = is_vv10(a.method)
    freq = "NumFreq" if num else "Freq"
    solv = " SMD(%s)" % SOLVENT["orca"].get(a.solvent.lower(), a.solvent) if a.solvent else ""
    maxcore = int(a.mem * 1000 * 0.75 / a.nproc)
    head = "%%pal nprocs %d end\n%%maxcore %d\n" % (a.nproc, maxcore)
    geom = "* xyz %d %d\n%s\n*\n" % (charge, mult, coords(atoms))
    common = "TightSCF %s%s" % (a.grid, solv)
    extra = (a.extra + "\n") if a.extra else ""
    optx = ("  Recalc_Hess %d\n" % a.recalc if a.recalc else "") + ("  MaxIter %d\n" % a.maxcycles if a.maxcycles else "")
    if a.elem:
        for el, bas in sorted(a.elem.items()):
            if bas.upper() == "SDD":
                sys.exit("ORCA has no valence basis called SDD (the name is an ECP only): run this system in Gaussian, "
                         "or give a basis ORCA has, e.g. --elem-basis %s=def2-TZVP" % el)
        head += "%basis\n" + "".join('  NewGTO %s "%s" end\n' % kv for kv in sorted(a.elem.items())) + "end\n"
    if job == "opt":
        key = "! %s %s Opt %s %s\n" % (a.method, a.basis, freq, common)
        blk = ("%%geom\n%send\n" % optx) if optx else ""
        return key + head + blk + extra + geom
    if job == "ts":
        key = "! %s %s OptTS %s %s\n" % (a.method, a.basis, freq, common)
        if a.hess:
            blk = '%%geom\n  InHess Read\n  InHessName "%s"\n%send\n' % (a.hess, optx)
        else:
            blk = "%%geom\n  Calc_Hess true\n%s%send\n" % ("  NumHess true\n" if num else "", optx)
        return key + head + blk + extra + geom
    if job == "irc":
        key = "! %s %s IRC %s\n" % (a.method, a.basis, common)
        if a.hess:
            blk = '%%irc\n  MaxIter %d\n  InitHess Read\n  Hess_Filename "%s"\nend\n' % (a.points, a.hess)
        else:
            blk = "%%irc\n  MaxIter %d\n  InitHess %s\nend\n" % (a.points, "calc_numfreq" if num else "calc_anfreq")
        return key + head + blk + extra + geom
    if job == "sp":
        return "! %s %s %s\n" % (a.method, a.sp_basis, common) + head + extra + geom
    if job == "stab":
        # UKS so that a restricted -> unrestricted instability is found and followed
        key = "! UKS %s %s %s\n" % (a.method, a.basis, common)
        return key + head + "%scf\n  STABPerform true\n  STABRestartUHFifUnstable true\nend\n" + extra + geom
    if job in ("analysis", "fukui"):
        key = "! %s %s %s Hirshfeld\n" % (a.method, a.basis if job == "analysis" else a.sp_basis, common)
        blk = ""
        if job == "analysis":
            nel = sum(ZNUM[s[0]] - ecp_core(ZNUM[s[0]]) for s in atoms) - charge
            homo = (nel + mult - 1) // 2 - 1
            blk = ("%%plots\n  dim1 80\n  dim2 80\n  dim3 80\n  Format Gaussian_Cube\n"
                   '  MO("%s_homo.cube", %d, 0);\n  MO("%s_lumo.cube", %d, 0);\n'
                   '  ElDens("%s_dens.cube");\n' % (name, homo, name, homo + 1, name))
            if mult > 1:
                blk += '  SpinDens("%s_spin.cube");\n' % name
            blk += "end\n"
        return key + head + blk + extra + geom
    raise ValueError(job)


# ------------------------------------------------------------- Gaussian

def g16_input(a, job, atoms, charge, mult, name):
    solv = ""
    if a.solvent:
        solv = " scrf=(smd,solvent=%s)" % SOLVENT["g16"].get(a.solvent.lower(), a.solvent)
    head = "%%chk=%s.chk\n%%nprocshared=%d\n%%mem=%dGB\n" % (name, a.nproc, a.mem)
    lvl = "%s/%s" % (a.method, a.basis)
    lvl_sp = "%s/%s" % (a.method, a.sp_basis)
    tail = ""
    from_chk = False
    gen = ""
    if a.elem:
        # general basis input: the default basis on the other elements, the named basis (and its ECP) on the listed ones
        ecp = [el for el, bas in sorted(a.elem.items()) if bas.upper() == "SDD" and sdd_core(ZNUM[el]) > 0]
        key = "genecp" if ecp else "gen"
        lvl = lvl_sp = "%s/%s" % (a.method, key)
        rest = sorted({s[0] for s in atoms} - set(a.elem), key=lambda e: ZNUM[e])
        other = a.sp_basis if job in ("sp", "fukui") else a.basis
        if rest:
            gen += "%s 0\n%s\n****\n" % (" ".join(rest), other)
        for el, bas in sorted(a.elem.items()):
            gen += "%s 0\n%s\n****\n" % (el, bas)
        gen += "\n"
        if ecp:
            gen += "".join("%s 0\n%s\n" % (el, a.elem[el]) for el in ecp) + "\n"
    # a second opt= in the route stops Gaussian ("Illegal IType or MSType generated by parse"),
    # so the options of the optimisation go into the one opt=(...)
    optx = (",recalcfc=%d" % a.recalc if a.recalc else "") + (",maxcycles=%d" % a.maxcycles if a.maxcycles else "")
    if job == "opt":
        route = "#p %s opt%s freq%s" % (lvl, "=(%s)" % optx[1:] if optx else "", solv)
    elif job == "ts":
        if a.chk:
            route = "#p %s opt=(ts,rcfc,noeigentest%s) freq%s geom=check guess=read" % (lvl, optx, solv)
            from_chk = True
        else:
            route = "#p %s opt=(ts,calcfc,noeigentest%s) freq%s" % (lvl, optx, solv)
    elif job == "irc":
        if a.chk:
            route = "#p %s irc=(rcfc,maxpoints=%d,stepsize=10,recorrect=never)%s geom=check guess=read" % (lvl, a.points, solv)
            from_chk = True
        else:
            route = "#p %s irc=(calcfc,maxpoints=%d,stepsize=10,recorrect=never)%s" % (lvl, a.points, solv)
    elif job == "sp":
        route = "#p %s scf=tight%s" % (lvl_sp, solv)
    elif job == "stab":
        route = "#p %s stable=opt%s" % (lvl, solv)
    elif job == "analysis":
        route = "#p %s scf=tight pop=(nboread,hirshfeld)%s" % (lvl, solv)
        tail = "$nbo bndidx $end\n\n"
    elif job == "fukui":
        route = "#p %s scf=tight pop=(nbo,hirshfeld)%s" % (lvl_sp, solv)
    else:
        raise ValueError(job)
    if a.extra:
        route += " " + a.extra
    if from_chk:
        head = "%%oldchk=%s\n" % a.chk + head
        body = "%d %d\n\n" % (charge, mult)
        if gen:                                  # the basis and its ECP come from the checkpoint as well
            route = route.replace("/genecp ", "/chkbasis ").replace("/gen ", "/chkbasis ")
    else:
        body = "%d %d\n%s\n\n" % (charge, mult, coords(atoms)) + gen
    return head + route + "\n\n" + name + "\n\n" + body + tail


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("program", choices=["orca", "g16"])
    ap.add_argument("job", choices=["opt", "ts", "irc", "sp", "analysis", "stab", "fukui"])
    ap.add_argument("xyz")
    ap.add_argument("-q", "--charge", type=int, required=True)
    ap.add_argument("-m", "--mult", type=int, required=True)
    ap.add_argument("--method")
    ap.add_argument("--basis", help="basis for opt, ts, irc, stab and analysis")
    ap.add_argument("--sp-basis", help="basis for sp and fukui")
    ap.add_argument("--solvent", help="SMD solvent name, e.g. toluene, water")
    ap.add_argument("--nproc", type=int, default=8)
    ap.add_argument("--mem", type=int, default=16, help="total memory in GB")
    ap.add_argument("--name", help="job name (default: <xyz stem>_<job>)")
    ap.add_argument("--outdir", default=".")
    ap.add_argument("--atoms", help="use only these atoms, 1-based, e.g. 1-12,15 (fragments)")
    ap.add_argument("--hess", help="ORCA: .hess file to start ts or irc from")
    ap.add_argument("--chk", help="Gaussian: checkpoint of a frequency job to start ts or irc from")
    ap.add_argument("--points", type=int, default=60, help="IRC points per direction (g16) / steps (ORCA)")
    ap.add_argument("--grid", default="DEFGRID3", help="ORCA integration grid keyword")
    ap.add_argument("--ion-mult", type=int, help="fukui: multiplicity of the N+1 and N-1 systems")
    ap.add_argument("--extra", help="text added to the route (g16; not a second opt=) or as extra input lines (ORCA)")
    ap.add_argument("--recalc", type=int, help="ts: recompute the Hessian every N optimisation steps "
                    "(a TS search that stops at the cycle limit or keeps oscillating)")
    ap.add_argument("--maxcycles", type=int, help="opt, ts: limit of optimisation cycles "
                    "(Gaussian does not go above its own cap: 120 for a 20-atom molecule)")
    ap.add_argument("--elem-basis", help="basis for single elements at every step, e.g. Zn=SDD (g16: with its ECP)")
    a = ap.parse_args()
    if a.recalc is not None and a.job != "ts":
        sys.exit("--recalc belongs to the ts job")
    if a.maxcycles is not None and a.job not in ("opt", "ts"):
        sys.exit("--maxcycles belongs to the opt and ts jobs")

    for k, v in DEFAULTS[a.program].items():
        if getattr(a, k) is None:
            setattr(a, k, v)
    if a.program == "g16":
        a.basis = a.basis.replace("def2-", "def2")
        a.sp_basis = a.sp_basis.replace("def2-", "def2")
    atoms = read_xyz(a.xyz)
    if a.atoms:
        atoms = pick(atoms, a.atoms)
    check_spin(atoms, a.charge, a.mult)
    a.elem = elem_basis(a.elem_basis, atoms)
    stem = os.path.splitext(os.path.basename(a.xyz))[0]
    name = a.name or "%s_%s" % (stem, a.job)
    write = orca_input if a.program == "orca" else g16_input
    ext = ".inp" if a.program == "orca" else ".gjf"
    os.makedirs(a.outdir, exist_ok=True)

    todo = [(name, a.charge, a.mult)]
    if a.job == "fukui":
        ion = a.ion_mult or (2 if a.mult == 1 else None)
        if ion is None:
            sys.exit("fukui for an open-shell system: give --ion-mult")
        check_spin(atoms, a.charge - 1, ion)
        todo = [(name + "_n", a.charge, a.mult), (name + "_an", a.charge - 1, ion),
                (name + "_cat", a.charge + 1, ion)]
    for nm, q, m in todo:
        path = os.path.join(a.outdir, nm + ext)
        if os.path.exists(path):
            sys.exit("%s exists; choose another --name" % path)
        text = write(a, a.job, atoms, q, m, nm)
        with open(path, "w") as fh:
            fh.write(text)
        print(path)


if __name__ == "__main__":
    main()
