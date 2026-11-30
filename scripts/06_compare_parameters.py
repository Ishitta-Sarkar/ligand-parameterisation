"""Compare the parameters produced by the routes, molecule by molecule.

  * partial charges: route A (GAFF2/AM1-BCC), route B (Sage/AM1-BCC), and two
    cheap reference charge models from RDKit (MMFF94, Gasteiger); for aspirin
    also SwissParam
  * total charge of each topology against the intended formal charge
  * atom typing: GAFF2 atom types, Sage vdW parameter ids, SwissParam (MMFF) types
  * number of bonded terms in each topology
  * equilibrium bond lengths and angles, route A against route B (and against
    SwissParam for aspirin)

Writes results/charges.json, results/topology_counts.json,
results/bonded_parameter_comparison.json, results/atom_types.json.
"""
import numpy as np
from rdkit import Chem
from rdkit.Chem import AllChem, rdPartialCharges

from common import INPUTS, PARAMS, RESULTS, ligands, read_json, write_json
import topology_tools as tt


def route_param_file(route, lid):
    return {"gaff2": PARAMS / "gaff2" / lid / f"{lid}_gaff2.itp",
            "openff": PARAMS / "openff" / lid / f"{lid}_sage.top",
            "swissparam": PARAMS / "swissparam" / lid / "server_output" / "lig1.itp"}[route]


def swissparam_to_input_order(values, lid):
    """Reorder a per-atom list from SwissParam order to inputs/<lid>.sdf order."""
    m = read_json(PARAMS / "swissparam" / lid / "atom_map.json")["map"]
    out = [None] * len(values)
    for sp_idx, in_idx in m.items():
        out[in_idx - 1] = values[int(sp_idx) - 1]
    return out


def swissparam_index_map(lid):
    m = read_json(PARAMS / "swissparam" / lid / "atom_map.json")["map"]
    return {int(k): v for k, v in m.items()}  # swissparam 1-based -> input 1-based


def rdkit_charges(lid):
    mol = Chem.MolFromMolFile(str(INPUTS / f"{lid}.sdf"), removeHs=False)
    props = AllChem.MMFFGetMoleculeProperties(mol, mmffVariant="MMFF94")
    mmff = [props.GetMMFFPartialCharge(i) for i in range(mol.GetNumAtoms())]
    rdPartialCharges.ComputeGasteigerCharges(mol)
    gast = [a.GetDoubleProp("_GasteigerCharge") for a in mol.GetAtoms()]
    elems = [a.GetSymbol() for a in mol.GetAtoms()]
    return mol, elems, mmff, gast


def stats(a, b):
    a, b = np.asarray(a), np.asarray(b)
    d = a - b
    return {"rmsd_e": round(float(np.sqrt(np.mean(d ** 2))), 4),
            "max_abs_diff_e": round(float(np.max(np.abs(d))), 4),
            "pearson_r": round(float(np.corrcoef(a, b)[0, 1]), 4)}


def smallest_ring(mol, atoms_1based):
    """Size of the smallest ring containing all the given atoms, or None."""
    idx = {a - 1 for a in atoms_1based}
    sizes = [len(r) for r in mol.GetRingInfo().AtomRings() if idx <= set(r)]
    return min(sizes) if sizes else None


def compare_terms(ref, other, mol):
    """ref/other: dicts from tt.harmonic_terms keyed by 1-based atom tuples in
    input order. Returns differences over the shared terms."""
    out = {}
    for kind, scale, unit in (("bonds", 10.0, "A"), ("angles", 1.0, "deg")):
        r, o = ref[kind], other[kind]
        keys = sorted(set(r) & set(o))
        d = np.array([(o[k][0] - r[k][0]) * scale for k in keys])
        kr = np.array([o[k][1] / r[k][1] for k in keys])
        out[kind] = {"n_shared": len(keys), "n_only_ref": len(set(r) - set(o)), "n_only_other": len(set(o) - set(r)),
                     f"mean_abs_diff_eq_{unit}": round(float(np.mean(np.abs(d))), 4),
                     f"max_abs_diff_eq_{unit}": round(float(np.max(np.abs(d))), 4),
                     "median_force_constant_ratio_other_over_ref": round(float(np.median(kr)), 3)}
        worst = keys[int(np.argmax(np.abs(d)))]
        out[kind]["largest_difference_term"] = {"atoms_1based": list(worst), f"ref_eq_{unit}": round(r[worst][0] * scale, 3),
                                                f"other_eq_{unit}": round(o[worst][0] * scale, 3),
                                                "smallest_ring_containing_term": smallest_ring(mol, worst)}
    return out


def remap_terms(bonds, angles, m):
    nb = {tuple(sorted((m[i], m[j]))): v for (i, j), v in bonds.items()}
    na = {}
    for (i, j, k), v in angles.items():
        a, b, c = m[i], m[j], m[k]
        na[(a, b, c) if a < c else (c, b, a)] = v
    return nb, na


def main():
    charges, counts, bonded, types = {}, {}, {}, {}
    for lig in ligands():
        lid, q = lig["id"], lig["formal_charge"]
        mol, elems, mmff, gast = rdkit_charges(lid)
        routes = ["gaff2", "openff"] + (["swissparam"] if lid == "aspirin_neutral" else [])
        at = {r: tt.atoms(route_param_file(r, lid)) for r in routes}
        q_route = {r: [a["charge"] for a in at[r]] for r in routes}
        if "swissparam" in routes:
            q_route["swissparam"] = swissparam_to_input_order(q_route["swissparam"], lid)
        for r in routes:
            assert len(q_route[r]) == mol.GetNumAtoms(), (lid, r)
        c = {"formal_charge": q, "elements": elems,
             "per_atom": {"gaff2_am1bcc": q_route["gaff2"], "sage_am1bcc": q_route["openff"],
                          "rdkit_mmff94": [round(x, 4) for x in mmff],
                          "rdkit_gasteiger": [round(x, 4) for x in gast]},
             "total_charge": {r: round(sum(v), 6) for r, v in q_route.items()},
             "comparisons": {"gaff2_am1bcc_vs_sage_am1bcc": stats(q_route["gaff2"], q_route["openff"]),
                             "gaff2_am1bcc_vs_mmff94": stats(q_route["gaff2"], mmff),
                             "gaff2_am1bcc_vs_gasteiger": stats(q_route["gaff2"], gast)}}
        if "swissparam" in routes:
            c["per_atom"]["swissparam"] = q_route["swissparam"]
            c["comparisons"]["gaff2_am1bcc_vs_swissparam"] = stats(q_route["gaff2"], q_route["swissparam"])
            c["comparisons"]["mmff94_vs_swissparam"] = stats(mmff, q_route["swissparam"])
        for r, tot in c["total_charge"].items():
            assert abs(tot - q) < 1e-3, (lid, r, tot)
        charges[lid] = c

        counts[lid] = {r: tt.count_terms(route_param_file(r, lid)) for r in routes}
        for r in routes:
            counts[lid][r]["atoms"] = len(at[r])

        sage_ids = read_json(PARAMS / "openff" / lid / f"{lid}_sage_parameter_ids.json")
        types[lid] = {"gaff2_types": [a["type"] for a in at["gaff2"]],
                      "n_distinct_gaff2_types": len({a["type"] for a in at["gaff2"]}),
                      "n_distinct_sage_vdw_ids": len(sage_ids["vdW"]),
                      "sage_parameter_ids": sage_ids}
        if "swissparam" in routes:
            types[lid]["swissparam_types"] = swissparam_to_input_order([a["type"] for a in at["swissparam"]], lid)

        ga = tt.harmonic_terms(route_param_file("gaff2", lid))
        sa = tt.harmonic_terms(route_param_file("openff", lid))
        g = {"bonds": ga[0], "angles": ga[1]}
        bonded[lid] = {"sage_vs_gaff2": compare_terms(g, {"bonds": sa[0], "angles": sa[1]}, mol)}
        if "swissparam" in routes:
            sb, sang = tt.harmonic_terms(route_param_file("swissparam", lid))
            sb, sang = remap_terms(sb, sang, swissparam_index_map(lid))
            bonded[lid]["swissparam_vs_gaff2"] = compare_terms(g, {"bonds": sb, "angles": sang}, mol)
        print(lid, c["comparisons"]["gaff2_am1bcc_vs_sage_am1bcc"], counts[lid]["gaff2"])

    write_json(RESULTS / "charges.json", charges)
    write_json(RESULTS / "topology_counts.json", counts)
    write_json(RESULTS / "bonded_parameter_comparison.json",
               {"note": "differences are other minus reference; reference is route A (GAFF2). Bond lengths in angstrom, angles in degrees. Force-constant ratio uses the GROMACS harmonic constants of both topologies.",
                "ligands": bonded})
    write_json(RESULTS / "atom_types.json", types)


if __name__ == "__main__":
    main()
