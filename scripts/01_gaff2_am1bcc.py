"""Route A: GAFF2 atom types and AM1-BCC charges with AmberTools, converted
to GROMACS format with acpype.

  antechamber -c bcc -at gaff2   (AM1 optimisation and charges in sqm)
  parmchk2 -s gaff2              (missing bonded terms; writes .frcmod)
  acpype -c user                 (keeps the charges in the mol2 file)

Outputs go to params/gaff2/<id>/; wall-clock times to results/timings_gaff2.json.
"""
import shutil
import subprocess
import sys
import time

from common import INPUTS, PARAMS, RESULTS, WORK, ligands, write_json


def run(cmd, cwd, log):
    with open(cwd / log, "w") as fh:
        subprocess.run(cmd, cwd=cwd, stdout=fh, stderr=subprocess.STDOUT, check=True)


def main(only=None):
    timings = {}
    for lig in ligands():
        lid, q = lig["id"], lig["formal_charge"]
        if only and lid not in only:
            continue
        wd = WORK / "gaff2" / lid
        shutil.rmtree(wd, ignore_errors=True)
        wd.mkdir(parents=True)
        shutil.copy(INPUTS / f"{lid}.sdf", wd / "in.sdf")
        t = {}
        t0 = time.perf_counter()
        run(["antechamber", "-i", "in.sdf", "-fi", "mdl", "-o", "LIG.mol2", "-fo", "mol2",
             "-c", "bcc", "-nc", str(q), "-at", "gaff2", "-rn", "LIG", "-s", "2", "-pf", "y"],
            wd, "antechamber.log")
        t["antechamber_am1bcc_s"] = time.perf_counter() - t0
        t0 = time.perf_counter()
        run(["parmchk2", "-i", "LIG.mol2", "-f", "mol2", "-o", "LIG.frcmod", "-s", "gaff2"],
            wd, "parmchk2.log")
        t["parmchk2_s"] = time.perf_counter() - t0
        t0 = time.perf_counter()
        run(["acpype", "-i", "LIG.mol2", "-b", "LIG", "-n", str(q), "-a", "gaff2", "-c", "user",
             "-o", "gmx"], wd, "acpype.log")
        t["acpype_s"] = time.perf_counter() - t0
        t["total_s"] = sum(t.values())
        timings[lid] = {k: round(v, 2) for k, v in t.items()}

        out = PARAMS / "gaff2" / lid
        shutil.rmtree(out, ignore_errors=True)
        out.mkdir(parents=True)
        shutil.copy(wd / "LIG.mol2", out / f"{lid}_gaff2_am1bcc.mol2")
        shutil.copy(wd / "LIG.frcmod", out / f"{lid}_gaff2.frcmod")
        ac = wd / "LIG.acpype"
        shutil.copy(ac / "LIG_GMX.itp", out / f"{lid}_gaff2.itp")
        shutil.copy(ac / "LIG_GMX.gro", out / f"{lid}_gaff2.gro")
        print(lid, timings[lid])
    if not only:
        write_json(RESULTS / "timings_gaff2.json",
                   {"note": "wall-clock seconds, one run per molecule, 8-core CPU workstation",
                    "ligands": timings})


if __name__ == "__main__":
    main(sys.argv[1:] or None)
