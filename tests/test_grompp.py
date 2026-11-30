"""Every committed topology is accepted by gmx grompp (vacuum set-up, no
warnings allowed). Skipped when GROMACS is not installed."""
import shutil
import subprocess

import pytest

import topology_tools as tt
from common import MDP, PARAMS, ligands

GMX = shutil.which("gmx")
CASES = [(r, l["id"]) for l in ligands() for r in ("gaff2", "openff")] + [("swissparam", "aspirin_neutral")]


@pytest.mark.skipif(GMX is None, reason="GROMACS not installed")
@pytest.mark.parametrize("route,lid", CASES, ids=[f"{r}-{l}" for r, l in CASES])
def test_grompp_vacuum(route, lid, tmp_path):
    from importlib import import_module
    files = import_module("05_run_gromacs").route_files(route, lid)
    param, gro, ffkey = files
    tt.write_vacuum_top(param, ffkey, tmp_path / "topol.top")
    run = lambda args: subprocess.run([GMX, "-quiet"] + args, cwd=tmp_path, check=True, capture_output=True)
    run(["editconf", "-f", str(gro), "-o", "start.gro", "-box", "8", "-c"])
    run(["grompp", "-f", str(MDP / "vac_em.mdp"), "-c", "start.gro", "-p", "topol.top", "-o", "em.tpr",
         "-maxwarn", "0"])
    assert (tmp_path / "em.tpr").exists()
