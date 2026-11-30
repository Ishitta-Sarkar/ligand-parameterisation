"""The archived SwissParam output is unmodified and is what the README says."""
import hashlib

from rdkit import Chem
from rdkit.Chem import AllChem

import topology_tools as tt
from common import INPUTS, PARAMS, read_json

SP = PARAMS / "swissparam" / "aspirin_neutral"


def test_checksums():
    for line in (SP / "server_output" / "SHA256SUMS").read_text().splitlines():
        digest, name = line.split()
        assert hashlib.sha256((SP / "server_output" / name).read_bytes()).hexdigest() == digest, name


def test_server_header():
    head = (SP / "server_output" / "lig1.itp").read_text().splitlines()[:4]
    assert any("SwissParam" in h and "22 Oct 2026" in h for h in head)


def test_charges_are_mmff94():
    mol = Chem.MolFromMolFile(str(INPUTS / "aspirin_neutral.sdf"), removeHs=False)
    props = AllChem.MMFFGetMoleculeProperties(mol, mmffVariant="MMFF94")
    m = read_json(SP / "atom_map.json")["map"]
    sp = tt.atoms(SP / "server_output" / "lig1.itp")
    for sp_idx, in_idx in m.items():
        assert abs(sp[int(sp_idx) - 1]["charge"] - props.GetMMFFPartialCharge(in_idx - 1)) < 1e-4


def test_atom_map_is_a_permutation_preserving_elements():
    m = {int(k): v for k, v in read_json(SP / "atom_map.json")["map"].items()}
    assert sorted(m) == sorted(m.values()) == list(range(1, 22))
    mol = Chem.MolFromMolFile(str(INPUTS / "aspirin_neutral.sdf"), removeHs=False)
    names = read_json(SP / "atom_map.json")["swissparam_atom_names"]
    for sp_idx, in_idx in m.items():
        assert names[sp_idx - 1][0] == mol.GetAtomWithIdx(in_idx - 1).GetSymbol()[0]
