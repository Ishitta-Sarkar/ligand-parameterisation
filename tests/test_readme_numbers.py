"""Every number quoted in README.md must match the files in results/.

The README tables are rebuilt from results/*.json with the same function that
printed them (scripts/10_summary.py) and every row must appear verbatim. The
numbers in the running text are checked one by one against
results/summary.json and the per-molecule files.
"""
import re
from importlib import import_module

import pytest

from common import PARAMS, RESULTS, ROOT, ligands, read_json

README = (ROOT / "README.md").read_text()
FLAT = " ".join(README.split())


def has(text):
    """True if text occurs in the README, ignoring line breaks and indentation."""
    return " ".join(text.split()) in FLAT
S = import_module("10_summary")
IDS = [l["id"] for l in ligands()]


@pytest.fixture(scope="module")
def res():
    return S.load()


@pytest.fixture(scope="module")
def summ(res):
    return S.summary(res)


def test_summary_json_is_current(summ):
    assert read_json(RESULTS / "summary.json") == summ


@pytest.mark.parametrize("name", ["molecules", "charges", "counts", "bonded", "minimisation", "water", "timing"])
def test_tables(res, name):
    for row in S.tables(res)[name]:
        assert row in README, row


def test_counts_of_runs(summ):
    assert summ["n_molecules"] == 8 and has("eight species in all")
    assert has(f"Executed, {summ['n_gromacs_topologies_tested_vacuum']} topologies (8 + 8 + 1)")
    assert has(f"({summ['n_water_box_runs']} runs)")
    assert has(f"All {summ['n_gromacs_topologies_tested_vacuum']} minimisations")
    assert has(f"500 ps, {summ['n_gromacs_topologies_tested_vacuum']} runs")
    assert has(f"500 ps NPT, {summ['n_water_box_runs']} runs")


def test_charge_text(summ, res):
    c = summ["charges"]
    ab = {l: res["charges"][l]["comparisons"]["gaff2_am1bcc_vs_sage_am1bcc"]["max_abs_diff_e"] for l in IDS}
    assert has(f"{c['a_vs_b_max_abs_diff_e']:.3f} e ({max(ab, key=ab.get)})")
    assert has(f"largest per-molecule RMSD is {c['a_vs_b_max_rmsd_e']:.4f} e")
    lo, hi = c["a_vs_mmff94_rmsd_range_e"]
    assert has(f"{lo:.3f}–{hi:.3f} e for MMFF94")
    lo, hi = c["a_vs_gasteiger_rmsd_range_e"]
    assert has(f"{lo:.3f}–{hi:.3f} e for\n  Gasteiger")
    assert c["swissparam_vs_mmff94_max_abs_diff_e"] == 0.0 and has("(largest difference 0.0 e)")
    assert has(f"RMSD of {c['swissparam_vs_a_rmsd_e']:.4f} e")
    assert has(f"was {c['conformer_max_range_e']:.3f} e\n  (`{c['conformer_max_range_molecule']}`)")
    cs = res["am1bcc_conformer_sensitivity"]
    assert cs["aspirin_neutral"]["max_per_atom_range_e"] == 0.0  # "identical charges" for aspirin


def test_bonded_text(summ, res):
    b = summ["bonded_sage_vs_gaff2"]
    assert has(f"within {b['max_abs_diff_b0_A']:.3f} Å everywhere")
    lo, hi = b["mean_abs_diff_theta0_range_deg"]
    assert has(f"{lo:.2f}–{hi:.2f}°")
    assert has(f"up to {b['max_abs_diff_theta0_deg']:.2f}°")
    bp = res["bonded_parameter_comparison"]["ligands"]
    for l in ("celecoxib", "indomethacin_neutral", "indomethacin_anion", "caffeine"):
        assert bp[l]["sage_vs_gaff2"]["angles"]["largest_difference_term"]["smallest_ring_containing_term"] == 5
    # ibuprofen and aspirin: angle centred on the carbonyl carbon
    from rdkit import Chem
    from common import INPUTS
    for l in ("ibuprofen_neutral", "ibuprofen_anion", "aspirin_neutral", "aspirin_anion"):
        t = bp[l]["sage_vs_gaff2"]["angles"]["largest_difference_term"]
        assert t["smallest_ring_containing_term"] is None
        mol = Chem.MolFromMolFile(str(INPUTS / f"{l}.sdf"), removeHs=False)
        centre = mol.GetAtomWithIdx(t["atoms_1based"][1] - 1)
        assert centre.GetSymbol() == "C" and any(
            b.GetBondType() == Chem.BondType.DOUBLE and b.GetOtherAtom(centre).GetSymbol() == "O" for b in centre.GetBonds()) \
            or (centre.GetSymbol() == "C" and sum(n.GetSymbol() == "O" for n in centre.GetNeighbors()) == 2)
    # Sage writes three improper terms per centre
    cnt = res["topology_counts"]
    assert all(cnt[l]["openff"]["improper_terms"] % 3 == 0 for l in IDS)
    # same bonds, angles and pairs in every route
    for l in IDS:
        vals = {(c["bonds"], c["angles"], c["pairs"]) for c in cnt[l].values()}
        assert len(vals) == 1


def test_gaff2_types_named_in_text(res):
    types = set(res["charges"] and read_json(RESULTS / "atom_types.json")["celecoxib"]["gaff2_types"])
    for t in ("ca", "cc", "cd", "nc", "na", "sy", "n8"):
        assert t in types and has(f"`{t}`")


def test_parmchk2_flagged_nothing():
    assert has("none were flagged for revision")
    for l in IDS:
        assert "ATTN" not in (PARAMS / "gaff2" / l / f"{l}_gaff2.frcmod").read_text()


def test_minimisation_text(summ, res):
    v = summ["vacuum_minimisation"]
    assert v["all_reached_emtol"] and v["max_final_force"] < 10
    assert has(f"largest\nfinal value {v['max_final_force']:.2f})")
    lo, hi = v["heavy_rmsd_to_xtb_range_A"]
    assert has(f"heavy-atom RMSDs were\n{lo:.3f}–{hi:.3f} Å")
    lo, hi = v["bond_rmsd_to_xtb_range_A"]
    assert has(f"bond-length RMSDs {lo:.4f}–{hi:.4f} Å")
    val = res["validation"]
    a = [val[f"gaff2/{l}"]["vacuum_minimisation"]["heavy_rmsd_to_xtb_A"] for l in IDS]
    b = [val[f"openff/{l}"]["vacuum_minimisation"]["heavy_rmsd_to_xtb_A"] for l in IDS]
    assert any(x < y for x, y in zip(a, b)) and any(y < x for x, y in zip(a, b))  # neither route always closer
    for route in ("gaff2", "openff"):
        for m in ("bond_rmsd_to_xtb_A", "angle_rmsd_to_xtb_deg"):
            vals = {l: val[f"{route}/{l}"]["vacuum_minimisation"][m] for l in IDS}
            assert max(vals, key=vals.get) == "aspirin_anion"


def test_swissparam_angle_text(summ, res):
    s = summ["swissparam_ester_angle"]
    assert s["atoms_1based"] == [2, 4, 5] and has("(atoms 2, 4, 5 in `inputs/aspirin_neutral.sdf`)")
    assert has(f"θ0 = {s['theta0_swissparam_deg']:.1f}°, against {s['theta0_gaff2_deg']:.2f}° in GAFF2")
    assert has(f"this angle is\n{s['minimised_swissparam_deg']:.1f}°, against {s['xtb_deg']:.1f}° in the xTB structure")
    devs = {r: res["validation"][f"{r}/aspirin_neutral"]["vacuum_minimisation"]["largest_angle_deviation_deg"]
            for r in ("gaff2", "openff", "swissparam")}
    assert max(devs, key=devs.get) == "swissparam"


def test_dynamics_text(summ, res):
    vm, w = summ["vacuum_md"], summ["water"]
    lo, hi = vm["temperature_range_K"]
    assert has(f"{lo:.1f}–{hi:.1f} K and no\nheavy-atom bond moved more than {vm['max_bond_deviation_A']:.3f} Å")
    assert has(f"there were {w['total_lincs_warnings']} LINCS warnings in total")
    lo, hi = w["temperature_range_K"]
    assert has(f"{lo:.1f}–{hi:.1f} K")
    lo, hi = w["density_range_kg_m3"]
    assert has(f"{lo:.1f}–{hi:.1f} kg m⁻³")
    assert has(f"in any frame was {w['max_bond_deviation_A']:.3f} Å")
    assert has(f"minimised structure was {w['max_ligand_rmsd_A']:.2f} Å")
    caf = [res["validation"][f"{r}/caffeine"]["water"]["npt_500ps"]["heavy_rmsd_to_minimised_A"]["max"]
           for r in ("gaff2", "openff")]
    assert max(caf) < 0.35 and has("stays below 0.35 Å")


def test_swissparam_provenance_stated():
    assert has("single submission")
    assert has("22 October 2026")
    hdr = (PARAMS / "swissparam" / "aspirin_neutral" / "server_output" / "lig1.itp").read_text()
    assert "22 Oct 2026" in hdr


def test_files_named_in_readme_exist():
    names = set(re.findall(r"`((?:results|figures|scripts|mdp|inputs|params|reference|docs|tests)/[A-Za-z0-9_./-]+\.[A-Za-z0-9]+)`", README))
    names |= set(re.findall(r"\]\(((?:figures|results|docs|params)/[^)]+)\)", README))
    assert len(names) > 10
    missing = [n for n in sorted(names) if not (ROOT / n).exists()]
    assert not missing, missing


def test_every_figure_is_referenced():
    for f in (ROOT / "figures").glob("*.png"):
        assert f"figures/{f.name}" in README, f.name


def _mdp(name):
    from common import MDP
    out = {}
    for ln in (MDP / name).read_text().splitlines():
        ln = ln.split(";")[0]
        if "=" in ln:
            k, v = ln.split("=", 1)
            out[k.strip()] = v.strip()
    return out


def test_run_settings_quoted_in_readme_match_mdp_files():
    em, vmd = _mdp("vac_em.mdp"), _mdp("vac_md.mdp")
    nvt, npt = _mdp("wat_nvt.mdp"), _mdp("wat_npt.mdp")
    assert em["integrator"] == "cg" and float(em["emtol"]) == 10 and has("below 10 kJ mol⁻¹ nm⁻¹")
    assert float(em["rcoulomb"]) == float(em["rvdw"]) == 3.0 and has("3.0 nm plain cut-off")
    assert vmd["integrator"] == "sd" and float(vmd["dt"]) == 0.001 and has("1 fs step")
    assert int(vmd["nsteps"]) * float(vmd["dt"]) == 500 and vmd["constraints"] == "none"
    assert int(nvt["nsteps"]) * float(nvt["dt"]) == 100 and has("100 ps NVT")
    assert int(npt["nsteps"]) * float(npt["dt"]) == 500 and has("500 ps NPT")
    assert npt["pcoupl"] == "C-rescale" and npt["tcoupl"] == "V-rescale" and float(npt["ref-t"]) == 300
    assert int(npt["nstxout-compressed"]) * float(npt["dt"]) == 2 and has("saved every 2 ps")
    assert float(npt["rcoulomb"]) == 1.0 and npt["coulombtype"] == "PME" and has("1.0 nm cut-offs")


def test_versions_quoted_in_readme_match_environment():
    env = (ROOT / "environment.yml").read_text()
    for pkg, ver, text in (("ambertools", "26.0", "AmberTools 26.0"), ("acpype", "2026.10.15", "acpype 2026.10.15"),
                           ("openff-toolkit-base", "0.19.0", "OpenFF Toolkit 0.19.0"),
                           ("openff-interchange-base", "0.5.5", "OpenFF Interchange 0.5.5"),
                           ("openff-forcefields", "2026.11.0", "openff-forcefields 2026.11.0"),
                           ("rdkit", "2026.09.2", "RDKit 2026.09.2"), ("gromacs", "2026.3", "GROMACS 2026.3"),
                           ("xtb", "6.7.1", "xtb 6.7.1")):
        assert f"{pkg}={ver}" in env and has(text)
    assert read_json(RESULTS / "timings_openff.json")["force_field"] == "openff_unconstrained-2.2.1.offxml"
