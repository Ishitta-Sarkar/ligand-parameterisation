"""The committed topologies: charge, atoms, elements and term counts."""
import pytest
from rdkit import Chem

import topology_tools as tt
from common import INPUTS, PARAMS, RESULTS, ligands, read_json

LIGS = ligands()
MASS_TO_ELEMENT = {1: "H", 12: "C", 14: "N", 16: "O", 19: "F", 32: "S", 35: "Cl"}


def files(lid):
    out = {"gaff2": PARAMS / "gaff2" / lid / f"{lid}_gaff2.itp",
           "openff": PARAMS / "openff" / lid / f"{lid}_sage.top"}
    if lid == "aspirin_neutral":
        out["swissparam"] = PARAMS / "swissparam" / lid / "server_output" / "lig1.itp"
    return out


@pytest.mark.parametrize("lig", LIGS, ids=[l["id"] for l in LIGS])
def test_total_charge_and_elements(lig):
    mol = Chem.MolFromMolFile(str(INPUTS / f"{lig['id']}.sdf"), removeHs=False)
    elems = sorted(a.GetSymbol() for a in mol.GetAtoms())
    for route, f in files(lig["id"]).items():
        atoms = tt.atoms(f)
        assert abs(sum(a["charge"] for a in atoms) - lig["formal_charge"]) < 1e-4, route
        assert sorted(MASS_TO_ELEMENT[round(a["mass"])] for a in atoms) == elems, route


@pytest.mark.parametrize("lig", LIGS, ids=[l["id"] for l in LIGS])
def test_route_a_and_b_keep_input_atom_order(lig):
    mol = Chem.MolFromMolFile(str(INPUTS / f"{lig['id']}.sdf"), removeHs=False)
    elems = [a.GetSymbol() for a in mol.GetAtoms()]
    for route in ("gaff2", "openff"):
        got = [MASS_TO_ELEMENT[round(a["mass"])] for a in tt.atoms(files(lig["id"])[route])]
        assert got == elems, route


def test_term_counts_match_results():
    stored = read_json(RESULTS / "topology_counts.json")
    for lig in LIGS:
        for route, f in files(lig["id"]).items():
            c = tt.count_terms(f)
            c["atoms"] = len(tt.atoms(f))
            assert c == stored[lig["id"]][route], (lig["id"], route)


def test_bonds_match_input_connectivity():
    for lig in LIGS:
        mol = Chem.MolFromMolFile(str(INPUTS / f"{lig['id']}.sdf"), removeHs=False)
        expected = {tuple(sorted((b.GetBeginAtomIdx() + 1, b.GetEndAtomIdx() + 1))) for b in mol.GetBonds()}
        for route in ("gaff2", "openff"):
            bonds, _ = tt.harmonic_terms(files(lig["id"])[route])
            assert set(bonds) == expected, (lig["id"], route)
