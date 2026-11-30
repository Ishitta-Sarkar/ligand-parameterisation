"""Usability checks in GROMACS for every molecule and route.

  vacuum : conjugate-gradient minimisation, then 500 ps Langevin dynamics at 300 K
  water  : TIP3P dodecahedron (1.2 nm margin), Na+ for the anions,
           steepest descent, 100 ps NVT, 500 ps NPT (routes A and B only;
           the SwissParam/CHARMM topology is checked in vacuum only)

Raw outputs stay in the scratch directory ($LIGPARAM_WORK/gmx). Run
06_analyse.py afterwards to turn them into results/*.json and figures.

Usage: python scripts/05_run_gromacs.py [--threads N] [--only id ...] [--routes gaff2 openff swissparam]
"""
import argparse
import os
import shutil
import subprocess
import time
from pathlib import Path

from common import MDP, PARAMS, WORK, ligands, write_json
import topology_tools as tt

GMX = os.environ.get("GMX", "gmx")


def gmx(args, cwd, log, stdin=None):
    env = dict(os.environ, GMX_MAXBACKUP="-1")
    with open(Path(cwd) / log, "a") as fh:
        fh.write("$ gmx " + " ".join(args) + "\n")
        fh.flush()
        subprocess.run([GMX, "-quiet"] + args, cwd=cwd, stdout=fh, stderr=subprocess.STDOUT,
                       input=stdin, text=True, check=True, env=env)


def route_files(route, lid):
    """(parameter file, starting .gro, defaults key) for one route."""
    if route == "gaff2":
        d = PARAMS / "gaff2" / lid
        return d / f"{lid}_gaff2.itp", d / f"{lid}_gaff2.gro", "amber"
    if route == "openff":
        d = PARAMS / "openff" / lid
        return d / f"{lid}_sage.top", d / f"{lid}_sage.gro", "openff"
    if route == "swissparam":
        d = PARAMS / "swissparam" / lid
        return d / "server_output" / "lig1.itp", d / f"{lid}_swissparam.gro", "charmm"
    raise ValueError(route)


def write_index(path, n_lig, n_total):
    def block(name, a, b):
        ids = list(range(a, b + 1))
        rows = [" ".join(str(i) for i in ids[k:k + 15]) for k in range(0, len(ids), 15)]
        return f"[ {name} ]\n" + "\n".join(rows) + "\n"
    Path(path).write_text(block("System", 1, n_total) + block("LIG", 1, n_lig))


def n_atoms_gro(path):
    return int(Path(path).read_text().splitlines()[1])


def vacuum(route, lig, threads):
    lid = lig["id"]
    param, gro, ffkey = route_files(route, lid)
    wd = WORK / "gmx" / route / lid / "vacuum"
    shutil.rmtree(wd, ignore_errors=True)
    wd.mkdir(parents=True)
    tt.write_vacuum_top(param, ffkey, wd / "topol.top")
    t = {}
    gmx(["editconf", "-f", str(gro), "-o", "start.gro", "-box", "8", "-c"], wd, "gmx.log")
    gmx(["grompp", "-f", str(MDP / "vac_em.mdp"), "-c", "start.gro", "-p", "topol.top", "-o", "em.tpr",
         "-maxwarn", "0"], wd, "gmx.log")
    t0 = time.perf_counter()
    gmx(["mdrun", "-deffnm", "em", "-ntmpi", "1", "-ntomp", "1"], wd, "gmx.log")
    t["em_s"] = time.perf_counter() - t0
    gmx(["grompp", "-f", str(MDP / "vac_md.mdp"), "-c", "em.gro", "-p", "topol.top", "-o", "md.tpr"],
        wd, "gmx.log")
    t0 = time.perf_counter()
    gmx(["mdrun", "-deffnm", "md", "-ntmpi", "1", "-ntomp", str(threads)], wd, "gmx.log")
    t["md_s"] = time.perf_counter() - t0
    return t


def water(route, lig, threads):
    lid, q = lig["id"], lig["formal_charge"]
    param, gro, _ = route_files(route, lid)
    wd = WORK / "gmx" / route / lid / "water"
    shutil.rmtree(wd, ignore_errors=True)
    wd.mkdir(parents=True)
    molname = tt.write_water_itp(param, wd / "ligand.itp")
    top = ['#include "amber99sb-ildn.ff/forcefield.itp"', '#include "ligand.itp"',
           '#include "amber99sb-ildn.ff/tip3p.itp"', '#include "amber99sb-ildn.ff/ions.itp"', "",
           "[ system ]", f"{molname} in TIP3P water", "", "[ molecules ]", f"{molname} 1", ""]
    (wd / "topol.top").write_text("\n".join(top))
    t = {}
    gmx(["editconf", "-f", str(gro), "-o", "box.gro", "-bt", "dodecahedron", "-d", "1.2", "-c"], wd, "gmx.log")
    gmx(["solvate", "-cp", "box.gro", "-cs", "spc216.gro", "-p", "topol.top", "-o", "solv.gro"], wd, "gmx.log")
    start = "solv.gro"
    if q != 0:
        gmx(["grompp", "-f", str(MDP / "wat_em.mdp"), "-c", "solv.gro", "-p", "topol.top", "-o", "ions.tpr",
             "-maxwarn", "1"], wd, "gmx.log")  # warning: net charge before ions are added
        gmx(["genion", "-s", "ions.tpr", "-o", "ions.gro", "-p", "topol.top", "-pname", "NA", "-nname", "CL",
             "-neutral"], wd, "gmx.log", stdin="SOL\n")
        start = "ions.gro"
    n_lig = len(tt.atoms(param))
    write_index(wd / "index.ndx", n_lig, n_atoms_gro(wd / start))
    for stage, mdp, conf, extra in (("em", "wat_em.mdp", start, []),
                                    ("nvt", "wat_nvt.mdp", "em.gro", []),
                                    ("npt", "wat_npt.mdp", "nvt.gro", ["-t", "nvt.cpt"])):
        gmx(["grompp", "-f", str(MDP / mdp), "-c", conf, "-r", conf, "-p", "topol.top", "-n", "index.ndx",
             "-o", f"{stage}.tpr"] + extra, wd, "gmx.log")
        t0 = time.perf_counter()
        gmx(["mdrun", "-deffnm", stage, "-ntmpi", "1", "-ntomp", str(threads)], wd, "gmx.log")
        t[f"{stage}_s"] = time.perf_counter() - t0
    return t


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--threads", type=int, default=8)
    ap.add_argument("--only", nargs="*")
    ap.add_argument("--routes", nargs="*", default=["gaff2", "openff", "swissparam"])
    ap.add_argument("--skip-water", action="store_true")
    a = ap.parse_args()
    timings = {}
    for route in a.routes:
        for lig in ligands():
            lid = lig["id"]
            if a.only and lid not in a.only:
                continue
            if route == "swissparam" and lid != "aspirin_neutral":
                continue
            key = f"{route}/{lid}"
            timings[key] = vacuum(route, lig, threads=1)
            if route != "swissparam" and not a.skip_water:
                timings[key].update(water(route, lig, a.threads))
            timings[key] = {k: round(v, 1) for k, v in timings[key].items()}
            print(key, timings[key], flush=True)
    write_json(WORK / "gmx" / "timings.json", timings)


if __name__ == "__main__":
    main()
