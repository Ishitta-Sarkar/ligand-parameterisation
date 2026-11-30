"""Small helpers for reading and recombining GROMACS topology files.

Each route writes its topology a little differently (acpype writes an .itp
with an [atomtypes] block, Interchange writes a complete .top, SwissParam
writes an .itp with CHARMM-style [defaults] expected from the caller). These
functions pull out the pieces needed to build a vacuum or a water-box
topology for any of them.
"""
import re
from pathlib import Path

DEFAULTS = {
    # nbfunc comb-rule gen-pairs fudgeLJ fudgeQQ
    "amber": "1 2 yes 0.5 0.8333",
    "openff": "1 2 yes 0.5 0.833333",
    "charmm": "1 2 yes 1.0 1.0",
}


def sections(text):
    """Return a list of (name, [lines]) in file order. Comment-only and blank
    lines are kept with the section they appear in."""
    out, name, buf = [], None, []
    for line in text.splitlines():
        m = re.match(r"\s*\[\s*([a-z_]+)\s*\]", line)
        if m:
            if name is not None or buf:
                out.append((name, buf))
            name, buf = m.group(1), []
        else:
            buf.append(line)
    out.append((name, buf))
    return out


def data_lines(lines):
    """Lines that carry data: not blank, not comments, not preprocessor."""
    res = []
    for ln in lines:
        s = ln.split(";")[0].strip()
        if s and not s.startswith("#"):
            res.append(s)
    return res


def split_topology(path):
    """Split a .top or .itp into (type_lines, molecule_block_text, molname).

    type_lines holds the [ atomtypes ] rows and, if present, a [ pairtypes ]
    section (SwissParam writes explicit CHARMM 1-4 Lennard-Jones pairs).

    The molecule block runs from [ moleculetype ] up to [ system ] (or end of
    file), with empty [ settles ] / [ exclusions ] sections dropped and any
    position-restraint #ifdef blocks removed."""
    text = Path(path).read_text()
    text = re.sub(r"#ifdef POSRES\w*.*?#endif", "", text, flags=re.S)
    secs = sections(text)
    atomtypes, pairtypes, mol, molname, inmol = [], [], [], None, False
    for name, lines in secs:
        if name == "atomtypes":
            atomtypes += data_lines(lines)
        elif name == "pairtypes":
            pairtypes += data_lines(lines)
        elif name == "moleculetype":
            inmol = True
            molname = data_lines(lines)[0].split()[0]
            mol.append(("moleculetype", lines))
        elif name in ("system", "molecules"):
            inmol = False
        elif inmol and name is not None:
            if name in ("settles", "exclusions") and not data_lines(lines):
                continue
            mol.append((name, lines))
    block = "\n".join(f"[ {n} ]\n" + "\n".join(ls) for n, ls in mol)
    if pairtypes:
        atomtypes = atomtypes + ["", "[ pairtypes ]"] + pairtypes
    return atomtypes, block, molname


def count_terms(path):
    """Count bonded terms in the (single) molecule of a topology file.

    Returns bonds, constraints, pairs, angles, proper dihedral terms (one per
    Fourier component), impropers. Impropers are dihedral functions 2 and 4,
    and acpype's type-9 lines in the section headed 'impropers'."""
    _, block, _ = split_topology(path)
    counts = {"bonds": 0, "constraints": 0, "pairs": 0, "angles": 0,
              "proper_dihedral_terms": 0, "improper_terms": 0}
    for name, lines in sections(block):
        rows = data_lines(lines)
        if name in ("bonds", "constraints", "pairs", "angles"):
            counts[name] += len(rows)
        elif name == "dihedrals":
            header = " ".join(lines[:1]).lower()
            for r in rows:
                func = int(r.split()[4])
                if func in (2, 4) or "improper" in header:
                    counts["improper_terms"] += 1
                else:
                    counts["proper_dihedral_terms"] += 1
    return counts


def atoms(path):
    """Per-atom (type, name, charge, mass) from the molecule block."""
    _, block, _ = split_topology(path)
    for name, lines in sections(block):
        if name == "atoms":
            res = []
            for r in data_lines(lines):
                f = r.split()
                res.append({"type": f[1], "name": f[4], "charge": float(f[6]), "mass": float(f[7])})
            return res
    raise ValueError("no [ atoms ] in " + str(path))


def harmonic_terms(path):
    """Bond (i, j) -> (b0 nm, kb) and angle (i, j, k) -> (theta0 deg, k), 1-based."""
    _, block, _ = split_topology(path)
    bonds, angles = {}, {}
    for name, lines in sections(block):
        for r in data_lines(lines):
            f = r.split()
            if name == "bonds":
                i, j = sorted((int(f[0]), int(f[1])))
                bonds[(i, j)] = (float(f[3]), float(f[4]))
            elif name == "angles":
                i, j, k = int(f[0]), int(f[1]), int(f[2])
                key = (i, j, k) if i < k else (k, j, i)
                angles[key] = (float(f[4]), float(f[5]))
    return bonds, angles


def write_vacuum_top(param_file, defaults_key, out_path, include_dir=None):
    atomtypes, block, molname = split_topology(param_file)
    txt = ["[ defaults ]", "; nbfunc comb-rule gen-pairs fudgeLJ fudgeQQ", DEFAULTS[defaults_key], "",
           "[ atomtypes ]"] + atomtypes + ["", block, "", "[ system ]", molname + " in vacuum", "",
           "[ molecules ]", f"{molname} 1", ""]
    Path(out_path).write_text("\n".join(txt))
    return molname


def write_water_itp(param_file, out_path):
    """Ligand atomtypes + moleculetype as one .itp to include after the
    AMBER force field in a water-box topology."""
    atomtypes, block, molname = split_topology(param_file)
    Path(out_path).write_text("\n".join(["[ atomtypes ]"] + atomtypes + ["", block, ""]))
    return molname
