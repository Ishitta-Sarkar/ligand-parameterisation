"""Build one 3D conformer with explicit hydrogens for each ligand.

SMILES -> RDKit, hydrogens added, ETKDGv3 embedding (fixed seed), MMFF94
optimisation. The heavy-atom formula is checked against PubChem's formula for
the neutral parent. Writes inputs/<id>.sdf and results/inputs.json.
"""
from rdkit import Chem
from rdkit.Chem import AllChem, rdMolDescriptors

from common import INPUTS, RESULTS, ligands, write_json

SEED = 20261129
PUBCHEM_FORMULA = {2662: "C17H14F3N3O2S", 3672: "C13H18O2", 3715: "C19H16ClNO4",
                   2519: "C8H10N4O2", 2244: "C9H8O4"}


def build(smiles):
    mol = Chem.AddHs(Chem.MolFromSmiles(smiles))
    params = AllChem.ETKDGv3()
    params.randomSeed = SEED
    if AllChem.EmbedMolecule(mol, params) != 0:
        raise RuntimeError("embedding failed: " + smiles)
    props = AllChem.MMFFGetMoleculeProperties(mol, mmffVariant="MMFF94")
    ff = AllChem.MMFFGetMoleculeForceField(mol, props)
    ff.Minimize(maxIts=5000)
    return mol, ff.CalcEnergy()


def main():
    INPUTS.mkdir(exist_ok=True)
    summary = {}
    for lig in ligands():
        mol, e = build(lig["smiles"])
        charge = Chem.GetFormalCharge(mol)
        assert charge == lig["formal_charge"], lig["id"]
        formula = rdMolDescriptors.CalcMolFormula(mol)
        parent = PUBCHEM_FORMULA[int(lig["pubchem_cid"])]
        if charge == 0:
            assert formula == parent, (lig["id"], formula, parent)
        mol.SetProp("_Name", lig["id"])
        Chem.MolToMolFile(mol, str(INPUTS / f"{lig['id']}.sdf"))
        summary[lig["id"]] = {
            "pubchem_cid": int(lig["pubchem_cid"]),
            "formula": formula,
            "formal_charge": charge,
            "n_atoms": mol.GetNumAtoms(),
            "n_heavy_atoms": mol.GetNumHeavyAtoms(),
            "n_rotatable_bonds": rdMolDescriptors.CalcNumRotatableBonds(mol),
            "mmff94_energy_kcal_mol": round(e, 3),
        }
        print(lig["id"], formula, mol.GetNumAtoms())
    write_json(RESULTS / "inputs.json", {"embedding_seed": SEED, "ligands": summary})


if __name__ == "__main__":
    main()
