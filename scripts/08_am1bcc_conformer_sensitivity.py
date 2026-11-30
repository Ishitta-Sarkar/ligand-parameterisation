"""How much do AM1-BCC charges depend on the conformer they are computed on?

For each molecule, up to five further conformers are generated (ETKDGv3,
fixed seed, heavy-atom RMSD pruning at 0.5 A, so rigid molecules give fewer;
MMFF94-optimised) and antechamber -c bcc is run on each, exactly as in
route A. The spread of each atom's charge across the input conformer and the
extra conformers is reported. antechamber minimises each structure with AM1
in sqm before the charges are computed, so conformers that relax to the same
AM1 minimum give the same charges.

Writes results/am1bcc_conformer_sensitivity.json.
"""
import shutil
import subprocess
import time

import numpy as np
from rdkit import Chem
from rdkit.Chem import AllChem

from common import INPUTS, RESULTS, WORK, ligands, read_json, write_json

N_EXTRA = 5
SEED = 7


def mol2_charges(path):
    lines = path.read_text().split("@<TRIPOS>ATOM")[1].split("@<TRIPOS>")[0].strip().splitlines()
    return [float(l.split()[8]) for l in lines]


def main():
    base = read_json(RESULTS / "charges.json")
    out = {}
    for lig in ligands():
        lid, q = lig["id"], lig["formal_charge"]
        ref = Chem.MolFromMolFile(str(INPUTS / f"{lid}.sdf"), removeHs=False)
        mol = Chem.Mol(ref)
        mol.RemoveAllConformers()
        p = AllChem.ETKDGv3()
        p.randomSeed = SEED
        p.pruneRmsThresh = 0.5
        cids = list(AllChem.EmbedMultipleConfs(mol, numConfs=N_EXTRA, params=p))
        AllChem.MMFFOptimizeMoleculeConfs(mol, mmffVariant="MMFF94", maxIters=5000)
        wd = WORK / "conformers" / lid
        shutil.rmtree(wd, ignore_errors=True)
        wd.mkdir(parents=True)
        charges = [base[lid]["per_atom"]["gaff2_am1bcc"]]
        t0 = time.perf_counter()
        for c in cids:
            sdf = wd / f"conf{c}.sdf"
            Chem.MolToMolFile(mol, str(sdf), confId=c)
            subprocess.run(["antechamber", "-i", sdf.name, "-fi", "mdl", "-o", f"conf{c}.mol2", "-fo", "mol2",
                            "-c", "bcc", "-nc", str(q), "-at", "gaff2", "-s", "0", "-pf", "y"],
                           cwd=wd, check=True, capture_output=True)
            charges.append(mol2_charges(wd / f"conf{c}.mol2"))
        arr = np.array(charges)
        spread = arr.max(axis=0) - arr.min(axis=0)
        worst = int(np.argmax(spread))
        elems = [a.GetSymbol() for a in ref.GetAtoms()]
        out[lid] = {"n_conformers": len(charges),
                    "mean_per_atom_sd_e": round(float(arr.std(axis=0).mean()), 4),
                    "max_per_atom_range_e": round(float(spread.max()), 4),
                    "max_range_atom": {"index_1based": worst + 1, "element": elems[worst]},
                    "per_atom_range_e": [round(float(x), 4) for x in spread],
                    "wall_s": round(time.perf_counter() - t0, 1)}
        print(lid, out[lid]["mean_per_atom_sd_e"], out[lid]["max_per_atom_range_e"], elems[worst], flush=True)
    write_json(RESULTS / "am1bcc_conformer_sensitivity.json", out)


if __name__ == "__main__":
    main()
