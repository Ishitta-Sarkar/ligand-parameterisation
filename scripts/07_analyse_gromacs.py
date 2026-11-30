"""Turn the GROMACS runs from 05_run_gromacs.py into results/validation.json.

For each molecule and route:
  vacuum minimisation : steps, final maximum force and potential energy;
                        heavy-atom RMSD of the minimised structure to the
                        input (MMFF94) conformer and to the GFN2-xTB
                        reference; RMS deviation of heavy-atom bond lengths
                        and bond angles from the xTB reference
  vacuum MD (500 ps)  : mean temperature; per-frame heavy-atom RMSD to the
                        minimised structure; largest deviation of any
                        heavy-atom bond from its xTB length in any frame
  water box (500 ps NPT, routes A and B): composition, mean temperature and
                        density, the same ligand measures as in vacuum,
                        and the number of LINCS warnings
"""
import os
import re
import subprocess
from pathlib import Path

import numpy as np

from common import INPUTS, RESULTS, ROOT, WORK, ligands, read_json, write_json
from geometry import (angle_values, bond_lengths, heavy_bonds_and_angles, kabsch_rmsd, read_gro_frames,
                      read_sdf_xyz, read_xyz)

GMX = os.environ.get("GMX", "gmx")
G = WORK / "gmx"
REF = ROOT / "reference" / "xtb"


def run(args, cwd, stdin=None):
    env = dict(os.environ, GMX_MAXBACKUP="-1")
    return subprocess.run([GMX, "-quiet"] + args, cwd=cwd, input=stdin, text=True, capture_output=True,
                          check=True, env=env).stdout


def energy_terms(edr, cwd, terms):
    """Mean of each requested energy term over the whole .edr file."""
    out = {}
    for t in terms:
        xvg = Path(cwd) / f"_{t}.xvg"
        run(["energy", "-f", edr, "-o", xvg.name], cwd, stdin=f"{t}\n0\n")
        vals = np.array([float(l.split()[1]) for l in xvg.read_text().splitlines() if l and l[0] not in "#@"])
        out[t] = {"mean": float(vals.mean()), "sd": float(vals.std())}
        xvg.unlink()
    return out


def em_summary(log):
    txt = Path(log).read_text()
    m = re.search(r"converged to (?:Fmax < \S+|machine precision) in (\d+) steps", txt)
    fmax = float(re.search(r"Maximum force\s+=\s+(\S+)", txt).group(1))
    epot = float(re.search(r"Potential Energy\s+=\s+(\S+)", txt).group(1))
    return {"steps": int(m.group(1)), "max_force_kJ_mol_nm": round(fmax, 2),
            "potential_kJ_mol": round(epot, 2), "reached_emtol": "converged to Fmax" in txt}


def order_map(route, lid, n):
    """Index array: input-order atom i is at position idx[i] in the route's files."""
    if route != "swissparam":
        return np.arange(n)
    m = read_json(ROOT / "params" / "swissparam" / lid / "atom_map.json")["map"]
    idx = np.empty(n, dtype=int)
    for sp, inp in m.items():
        idx[inp - 1] = int(sp) - 1
    return idx


def ligand_frames(wd, stage, n_lig, group):
    out = Path(wd) / f"_{stage}_lig.gro"
    run(["trjconv", "-f", f"{stage}.xtc", "-s", f"{stage}.tpr", "-o", out.name, "-pbc", "mol"] +
        (["-n", "index.ndx"] if group == "LIG" else []), wd, stdin=f"{group}\n")
    frames = read_gro_frames(out)
    out.unlink()
    return [f[:n_lig] for f in frames]


def geometry_block(xyz, mol, ref_xyz, inp_xyz):
    heavy, bonds, angles = heavy_bonds_and_angles(mol)
    db = bond_lengths(xyz, bonds) - bond_lengths(ref_xyz, bonds)
    da = angle_values(xyz, angles) - angle_values(ref_xyz, angles)
    worst = int(np.argmax(np.abs(da)))
    return {"heavy_rmsd_to_input_A": round(kabsch_rmsd(xyz[heavy], inp_xyz[heavy]), 3),
            "heavy_rmsd_to_xtb_A": round(kabsch_rmsd(xyz[heavy], ref_xyz[heavy]), 3),
            "bond_rmsd_to_xtb_A": round(float(np.sqrt(np.mean(db ** 2))), 4),
            "angle_rmsd_to_xtb_deg": round(float(np.sqrt(np.mean(da ** 2))), 2),
            "largest_angle_deviation_deg": round(float(np.max(np.abs(da))), 1),
            "largest_angle_deviation_atoms_1based": [int(x) + 1 for x in angles[worst]],
            "largest_angle_deviation_values_deg": {"minimised": round(float(angle_values(xyz, [angles[worst]])[0]), 1),
                                                   "xtb": round(float(angle_values(ref_xyz, [angles[worst]])[0]), 1)}}


def trajectory_block(frames, mol, em_xyz, ref_xyz):
    heavy, bonds, _ = heavy_bonds_and_angles(mol)
    ref_b = bond_lengths(ref_xyz, bonds)
    rmsd = np.array([kabsch_rmsd(f[heavy], em_xyz[heavy]) for f in frames])
    dev = np.array([np.max(np.abs(bond_lengths(f, bonds) - ref_b)) for f in frames])
    meanb = np.mean([bond_lengths(f, bonds) for f in frames], axis=0)
    return {"n_frames": len(frames),
            "heavy_rmsd_to_minimised_A": {"mean": round(float(rmsd.mean()), 3), "max": round(float(rmsd.max()), 3)},
            "max_bond_deviation_any_frame_A": round(float(dev.max()), 3),
            "mean_bond_rmsd_to_xtb_A": round(float(np.sqrt(np.mean((meanb - ref_b) ** 2))), 4),
            "rmsd_series_A": [round(float(x), 3) for x in rmsd]}


def composition(top):
    mols = {}
    txt = Path(top).read_text().split("[ molecules ]")[1]
    for ln in txt.splitlines():
        f = ln.split(";")[0].split()
        if len(f) == 2:
            mols[f[0]] = mols.get(f[0], 0) + int(f[1])
    return mols


def main():
    out = {}
    for route in ("gaff2", "openff", "swissparam"):
        for lig in ligands():
            lid = lig["id"]
            vd = G / route / lid / "vacuum"
            if not vd.exists():
                continue
            mol, inp = read_sdf_xyz(INPUTS / f"{lid}.sdf")
            ref = read_xyz(REF / f"{lid}_gfn2.xyz")
            n = mol.GetNumAtoms()
            idx = order_map(route, lid, n)
            em_xyz = read_gro_frames(vd / "em.gro")[0][idx]
            r = {"vacuum_minimisation": em_summary(vd / "em.log")}
            r["vacuum_minimisation"].update(geometry_block(em_xyz, mol, ref, inp))
            frames = [f[idx] for f in ligand_frames(vd, "md", n, "System")]
            r["vacuum_md_500ps"] = trajectory_block(frames, mol, em_xyz, ref)
            r["vacuum_md_500ps"]["temperature_K"] = round(energy_terms("md.edr", vd, ["Temperature"])["Temperature"]["mean"], 1)
            wd = G / route / lid / "water"
            if wd.exists():
                w = {"composition": composition(wd / "topol.top"),
                     "total_atoms": int((wd / "npt.gro").read_text().splitlines()[1]) if (wd / "npt.gro").exists() else None,
                     "em": em_summary(wd / "em.log")}
                e = energy_terms("npt.edr", wd, ["Temperature", "Density"])
                w["npt_temperature_K"] = round(e["Temperature"]["mean"], 1)
                w["npt_density_kg_m3"] = round(e["Density"]["mean"], 1)
                w["lincs_warnings"] = (wd / "gmx.log").read_text().count("LINCS WARNING")
                lig_em = read_gro_frames(wd / "em.gro")[0][:n]  # mdrun writes the final frame with molecules whole
                fr = ligand_frames(wd, "npt", n, "LIG")
                w["npt_500ps"] = trajectory_block(fr, mol, lig_em, ref)
                r["water"] = w
            out[f"{route}/{lid}"] = r
            print(route, lid, r["vacuum_minimisation"]["heavy_rmsd_to_xtb_A"],
                  r["vacuum_md_500ps"]["max_bond_deviation_any_frame_A"])
    write_json(RESULTS / "validation.json", out)


if __name__ == "__main__":
    main()
