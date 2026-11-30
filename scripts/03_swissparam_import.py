"""Route C (one molecule only): import the SwissParam output for neutral aspirin.

The files in params/swissparam/aspirin_neutral/server_output/ were returned by
the SwissParam web server (header time stamp 22 Oct 2026) for aspirin
submitted as a SMILES string. They are stored unmodified (see SHA256SUMS).
This script does not contact the server. It

  * maps the SwissParam atom order onto inputs/aspirin_neutral.sdf,
  * writes the input conformer (inputs/aspirin_neutral.sdf), reordered to the
    SwissParam atom order, as a .gro file, so that all three routes start
    their minimisations from the same geometry, and
  * records the mapping in params/swissparam/aspirin_neutral/atom_map.json.
"""
from rdkit import Chem
from rdkit.Chem import AllChem

from common import INPUTS, PARAMS, write_json

SP = PARAMS / "swissparam" / "aspirin_neutral"
TEMPLATE = "CC(=O)Oc1ccccc1C(=O)O"


def main():
    pdb = Chem.MolFromPDBFile(str(SP / "server_output" / "lig1.pdb"), removeHs=False, sanitize=False)
    pdb = AllChem.AssignBondOrdersFromTemplate(Chem.AddHs(Chem.MolFromSmiles(TEMPLATE)), pdb)
    ref = Chem.MolFromMolFile(str(INPUTS / "aspirin_neutral.sdf"), removeHs=False)
    match = ref.GetSubstructMatch(pdb)  # match[i] = ref index of SwissParam atom i
    assert len(match) == ref.GetNumAtoms() == pdb.GetNumAtoms() == 21
    names = [a.GetPDBResidueInfo().GetName().strip() for a in pdb.GetAtoms()]
    conf = ref.GetConformer()
    lines = ["aspirin, input conformer in SwissParam atom order", f"{pdb.GetNumAtoms():5d}"]
    for i, a in enumerate(pdb.GetAtoms()):
        p = conf.GetAtomPosition(match[i])
        lines.append(f"{1:5d}{'LIG1':<5s}{names[i]:>5s}{i + 1:5d}{p.x / 10:8.3f}{p.y / 10:8.3f}{p.z / 10:8.3f}")
    lines.append(f"{6.0:10.5f}{6.0:10.5f}{6.0:10.5f}")
    (SP / "aspirin_neutral_swissparam.gro").write_text("\n".join(lines) + "\n")
    write_json(SP / "atom_map.json", {
        "description": "swissparam_index (1-based, order in lig1.itp) -> index in inputs/aspirin_neutral.sdf (1-based)",
        "map": {str(i + 1): int(m) + 1 for i, m in enumerate(match)},
        "swissparam_atom_names": names,
    })
    print("mapped", len(match), "atoms")


if __name__ == "__main__":
    main()
