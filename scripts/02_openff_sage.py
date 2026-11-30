"""Route B: OpenFF Sage 2.2.1 (SMIRNOFF), AM1-BCC charges from AmberTools,
written to GROMACS format with OpenFF Interchange.

The unconstrained variant of the force field is used so that X-H bonds keep
their harmonic terms; constraints are applied in the .mdp files instead, the
same way as for route A. The AM1-BCC charges are computed on the same input
conformer used by route A.

Outputs go to params/openff/<id>/; times to results/timings_openff.json.
"""
import shutil
import sys
import time
import warnings

from openff.interchange import Interchange
from openff.toolkit import ForceField, Molecule
from openff.toolkit.utils.toolkits import AmberToolsToolkitWrapper

from common import INPUTS, PARAMS, RESULTS, WORK, ligands, write_json

FF_NAME = "openff_unconstrained-2.2.1.offxml"


def main(only=None):
    warnings.filterwarnings("ignore")
    ff = ForceField(FF_NAME)
    timings = {}
    for lig in ligands():
        lid = lig["id"]
        if only and lid not in only:
            continue
        mol = Molecule.from_file(str(INPUTS / f"{lid}.sdf"), file_format="sdf")
        assert mol.total_charge.m == lig["formal_charge"]
        t = {}
        t0 = time.perf_counter()
        mol.assign_partial_charges("am1bcc", use_conformers=mol.conformers,
                                   toolkit_registry=AmberToolsToolkitWrapper())
        t["am1bcc_s"] = time.perf_counter() - t0
        t0 = time.perf_counter()
        inter = Interchange.from_smirnoff(ff, [mol], charge_from_molecules=[mol])
        t["parameter_assignment_s"] = time.perf_counter() - t0
        wd = WORK / "openff" / lid
        shutil.rmtree(wd, ignore_errors=True)
        wd.mkdir(parents=True)
        inter.box = [6.0, 6.0, 6.0]
        t0 = time.perf_counter()
        inter.to_gromacs(prefix=str(wd / lid), decimal=6)
        t["gromacs_export_s"] = time.perf_counter() - t0
        t["total_s"] = sum(t.values())
        timings[lid] = {k: round(v, 2) for k, v in t.items()}

        out = PARAMS / "openff" / lid
        shutil.rmtree(out, ignore_errors=True)
        out.mkdir(parents=True)
        shutil.copy(wd / f"{lid}.top", out / f"{lid}_sage.top")
        shutil.copy(wd / f"{lid}.gro", out / f"{lid}_sage.gro")
        # SMIRNOFF parameter ids for each term, kept for the comparison tables
        labels = ff.label_molecules(mol.to_topology())[0]
        ids = {k: sorted({p.id for p in labels[k].values()})
               for k in ("Bonds", "Angles", "ProperTorsions", "ImproperTorsions", "vdW")}
        write_json(out / f"{lid}_sage_parameter_ids.json", ids)
        print(lid, timings[lid])
    if not only:
        write_json(RESULTS / "timings_openff.json",
                   {"note": "wall-clock seconds, one run per molecule, 8-core CPU workstation",
                    "force_field": FF_NAME, "ligands": timings})


if __name__ == "__main__":
    main(sys.argv[1:] or None)
