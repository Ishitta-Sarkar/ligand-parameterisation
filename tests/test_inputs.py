"""inputs/*.sdf agree with ligands.csv."""
import pytest
from rdkit import Chem
from rdkit.Chem import rdMolDescriptors

from common import INPUTS, RESULTS, ligands, read_json

LIGS = ligands()


@pytest.mark.parametrize("lig", LIGS, ids=[l["id"] for l in LIGS])
def test_sdf_matches_smiles_and_charge(lig):
    mol = Chem.MolFromMolFile(str(INPUTS / f"{lig['id']}.sdf"), removeHs=False)
    assert mol.GetConformer().Is3D()
    assert all(a.GetNumImplicitHs() == 0 for a in mol.GetAtoms())  # hydrogens are explicit
    assert Chem.GetFormalCharge(mol) == lig["formal_charge"]
    expected = Chem.CanonSmiles(lig["smiles"])
    assert Chem.MolToSmiles(Chem.RemoveHs(mol)) == expected


def test_inputs_json_matches_files():
    data = read_json(RESULTS / "inputs.json")["ligands"]
    assert set(data) == {l["id"] for l in LIGS}
    for lid, d in data.items():
        mol = Chem.MolFromMolFile(str(INPUTS / f"{lid}.sdf"), removeHs=False)
        assert d["n_atoms"] == mol.GetNumAtoms()
        assert d["formula"] == rdMolDescriptors.CalcMolFormula(mol)


def test_neutral_formulas_match_pubchem():
    # molecular formulas of the parent compounds as listed by PubChem
    pubchem = {2662: "C17H14F3N3O2S", 3672: "C13H18O2", 3715: "C19H16ClNO4", 2519: "C8H10N4O2", 2244: "C9H8O4"}
    for l in LIGS:
        if l["formal_charge"] == 0:
            mol = Chem.MolFromSmiles(l["smiles"])
            assert rdMolDescriptors.CalcMolFormula(mol) == pubchem[int(l["pubchem_cid"])]
