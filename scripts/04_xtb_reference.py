"""Independent reference geometry: GFN2-xTB gas-phase optimisation of each
input conformer (xtb --opt tight). Used only to judge the geometries that the
force-field minimisations produce; xTB is not one of the routes compared.

Writes reference/xtb/<id>_gfn2.xyz and results/xtb_reference.json.
"""
import re
import shutil
import subprocess
import time

from rdkit import Chem

from common import INPUTS, RESULTS, ROOT, WORK, ligands, write_json

OUT = ROOT / "reference" / "xtb"


def main():
    OUT.mkdir(parents=True, exist_ok=True)
    summary = {}
    for lig in ligands():
        lid = lig["id"]
        wd = WORK / "xtb" / lid
        shutil.rmtree(wd, ignore_errors=True)
        wd.mkdir(parents=True)
        mol = Chem.MolFromMolFile(str(INPUTS / f"{lid}.sdf"), removeHs=False)
        Chem.MolToXYZFile(mol, str(wd / "in.xyz"))
        t0 = time.perf_counter()
        p = subprocess.run(["xtb", "in.xyz", "--gfn", "2", "--opt", "tight", "--chrg", str(lig["formal_charge"])],
                           cwd=wd, capture_output=True, text=True, check=True,
                           env={"OMP_NUM_THREADS": "4", "PATH": __import__("os").environ["PATH"]})
        dt = time.perf_counter() - t0
        (wd / "xtb.log").write_text(p.stdout)
        assert "GEOMETRY OPTIMIZATION CONVERGED" in p.stdout, lid
        energy = float(re.findall(r"TOTAL ENERGY\s+(-?\d+\.\d+)\s+Eh", p.stdout)[-1])
        shutil.copy(wd / "xtbopt.xyz", OUT / f"{lid}_gfn2.xyz")
        summary[lid] = {"total_energy_Eh": energy, "wall_s": round(dt, 2)}
        print(lid, summary[lid])
    write_json(RESULTS / "xtb_reference.json", {"method": "GFN2-xTB, gas phase, --opt tight",
                                                "ligands": summary})


if __name__ == "__main__":
    main()
