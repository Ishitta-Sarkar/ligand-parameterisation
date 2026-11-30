"""Collect the headline numbers into results/summary.json and print the
Markdown tables used in README.md. tests/test_readme_numbers.py rebuilds the
same tables from results/ and checks that every row is in the README.
"""
import numpy as np

from common import RESULTS, ligands, read_json, write_json

IDS = [l["id"] for l in ligands()]


def load():
    return {n: read_json(RESULTS / f"{n}.json") for n in
            ("inputs", "charges", "topology_counts", "bonded_parameter_comparison", "validation",
             "timings_gaff2", "timings_openff", "am1bcc_conformer_sensitivity", "xtb_reference")}


def f(x, nd):
    return f"{x:.{nd}f}"


def tables(r):
    inp, ch, cnt = r["inputs"]["ligands"], r["charges"], r["topology_counts"]
    bp, val = r["bonded_parameter_comparison"]["ligands"], r["validation"]
    ta, tb, cs = r["timings_gaff2"]["ligands"], r["timings_openff"]["ligands"], r["am1bcc_conformer_sensitivity"]
    t = {}
    rows = ["| Molecule | PubChem CID | Formula | Atoms | Net charge | Rotatable bonds |", "|---|---|---|---|---|---|"]
    for l in IDS:
        d = inp[l]
        rows.append(f"| `{l}` | {d['pubchem_cid']} | {d['formula']} | {d['n_atoms']} | {d['formal_charge']} | {d['n_rotatable_bonds']} |")
    t["molecules"] = rows

    rows = ["| Molecule | A vs B (RMSD / max, e) | A vs MMFF94 (RMSD, e) | A vs Gasteiger (RMSD, e) | Spread over conformers (max range, e) |",
            "|---|---|---|---|---|"]
    for l in IDS:
        c = ch[l]["comparisons"]
        ab = c["gaff2_am1bcc_vs_sage_am1bcc"]
        rows.append(f"| `{l}` | {f(ab['rmsd_e'], 4)} / {f(ab['max_abs_diff_e'], 4)} | {f(c['gaff2_am1bcc_vs_mmff94']['rmsd_e'], 3)} | "
                    f"{f(c['gaff2_am1bcc_vs_gasteiger']['rmsd_e'], 3)} | {f(cs[l]['max_per_atom_range_e'], 3)} ({cs[l]['n_conformers']} conformers) |")
    t["charges"] = rows

    rows = ["| Molecule | Route | Bonds | Angles | Proper dihedral terms | Improper terms | 1-4 pairs |", "|---|---|---|---|---|---|---|"]
    for l in IDS:
        for route, name in (("gaff2", "A"), ("openff", "B"), ("swissparam", "C")):
            if route in cnt[l]:
                c = cnt[l][route]
                rows.append(f"| `{l}` | {name} | {c['bonds']} | {c['angles']} | {c['proper_dihedral_terms']} | {c['improper_terms']} | {c['pairs']} |")
    t["counts"] = rows

    rows = ["| Molecule | Bonds: mean / max abs. difference in b0 (Å) | Angles: mean / max abs. difference in θ0 (°) |", "|---|---|---|"]
    for l in IDS:
        b = bp[l]["sage_vs_gaff2"]
        rows.append(f"| `{l}` | {f(b['bonds']['mean_abs_diff_eq_A'], 4)} / {f(b['bonds']['max_abs_diff_eq_A'], 4)} | "
                    f"{f(b['angles']['mean_abs_diff_eq_deg'], 2)} / {f(b['angles']['max_abs_diff_eq_deg'], 2)} |")
    t["bonded"] = rows

    rows = ["| Molecule | Route | Steps | Final max. force (kJ mol⁻¹ nm⁻¹) | Heavy-atom RMSD to input (Å) | Heavy-atom RMSD to xTB (Å) | Bond RMSD to xTB (Å) | Angle RMSD to xTB (°) |",
            "|---|---|---|---|---|---|---|---|"]
    for l in IDS:
        for route, name in (("gaff2", "A"), ("openff", "B"), ("swissparam", "C")):
            k = f"{route}/{l}"
            if k in val:
                e = val[k]["vacuum_minimisation"]
                rows.append(f"| `{l}` | {name} | {e['steps']} | {f(e['max_force_kJ_mol_nm'], 2)} | {f(e['heavy_rmsd_to_input_A'], 3)} | "
                            f"{f(e['heavy_rmsd_to_xtb_A'], 3)} | {f(e['bond_rmsd_to_xtb_A'], 4)} | {f(e['angle_rmsd_to_xtb_deg'], 2)} |")
    t["minimisation"] = rows

    rows = ["| Molecule | Route | Waters | Na⁺ | Mean T (K) | Mean density (kg m⁻³) | LINCS warnings | Ligand RMSD, mean / max (Å) | Largest bond deviation (Å) |",
            "|---|---|---|---|---|---|---|---|---|"]
    for l in IDS:
        for route, name in (("gaff2", "A"), ("openff", "B")):
            w = val[f"{route}/{l}"]["water"]
            n = w["npt_500ps"]
            rows.append(f"| `{l}` | {name} | {w['composition']['SOL']} | {w['composition'].get('NA', 0)} | {f(w['npt_temperature_K'], 1)} | "
                        f"{f(w['npt_density_kg_m3'], 1)} | {w['lincs_warnings']} | {f(n['heavy_rmsd_to_minimised_A']['mean'], 2)} / "
                        f"{f(n['heavy_rmsd_to_minimised_A']['max'], 2)} | {f(n['max_bond_deviation_any_frame_A'], 3)} |")
    t["water"] = rows

    rows = ["| Molecule | Route A total (s) | of which antechamber/sqm (s) | Route B total (s) | of which AM1-BCC (s) |", "|---|---|---|---|---|"]
    for l in IDS:
        rows.append(f"| `{l}` | {f(ta[l]['total_s'], 2)} | {f(ta[l]['antechamber_am1bcc_s'], 2)} | {f(tb[l]['total_s'], 2)} | {f(tb[l]['am1bcc_s'], 2)} |")
    t["timing"] = rows
    return t


def summary(r):
    ch, val, bp = r["charges"], r["validation"], r["bonded_parameter_comparison"]["ligands"]
    ab = [ch[l]["comparisons"]["gaff2_am1bcc_vs_sage_am1bcc"] for l in IDS]
    mm = [ch[l]["comparisons"]["gaff2_am1bcc_vs_mmff94"]["rmsd_e"] for l in IDS]
    ga = [ch[l]["comparisons"]["gaff2_am1bcc_vs_gasteiger"]["rmsd_e"] for l in IDS]
    cs = r["am1bcc_conformer_sensitivity"]
    vac = [v["vacuum_minimisation"] for k, v in val.items()]
    md_v = [v["vacuum_md_500ps"] for v in val.values()]
    wat = [v["water"] for v in val.values() if "water" in v]
    allb = [bp[l]["sage_vs_gaff2"] for l in IDS]
    sp = val["swissparam/aspirin_neutral"]["vacuum_minimisation"]
    spb = bp["aspirin_neutral"]["swissparam_vs_gaff2"]["angles"]["largest_difference_term"]
    return {
        "n_molecules": len(IDS),
        "n_gromacs_topologies_tested_vacuum": len(val),
        "n_water_box_runs": len(wat),
        "charges": {
            "a_vs_b_max_abs_diff_e": max(x["max_abs_diff_e"] for x in ab),
            "a_vs_b_max_rmsd_e": max(x["rmsd_e"] for x in ab),
            "a_vs_mmff94_rmsd_range_e": [min(mm), max(mm)],
            "a_vs_gasteiger_rmsd_range_e": [min(ga), max(ga)],
            "swissparam_vs_mmff94_max_abs_diff_e": ch["aspirin_neutral"]["comparisons"]["mmff94_vs_swissparam"]["max_abs_diff_e"],
            "swissparam_vs_a_rmsd_e": ch["aspirin_neutral"]["comparisons"]["gaff2_am1bcc_vs_swissparam"]["rmsd_e"],
            "conformer_max_range_e": max(cs[l]["max_per_atom_range_e"] for l in IDS),
            "conformer_max_range_molecule": max(IDS, key=lambda l: cs[l]["max_per_atom_range_e"]),
            "conformer_mean_sd_range_e": [min(cs[l]["mean_per_atom_sd_e"] for l in IDS), max(cs[l]["mean_per_atom_sd_e"] for l in IDS)],
        },
        "bonded_sage_vs_gaff2": {
            "max_abs_diff_b0_A": max(b["bonds"]["max_abs_diff_eq_A"] for b in allb),
            "max_abs_diff_theta0_deg": max(b["angles"]["max_abs_diff_eq_deg"] for b in allb),
            "mean_abs_diff_theta0_range_deg": [min(b["angles"]["mean_abs_diff_eq_deg"] for b in allb),
                                               max(b["angles"]["mean_abs_diff_eq_deg"] for b in allb)],
        },
        "vacuum_minimisation": {
            "all_reached_emtol": all(e["reached_emtol"] for e in vac),
            "max_final_force": max(e["max_force_kJ_mol_nm"] for e in vac),
            "heavy_rmsd_to_xtb_range_A": [min(e["heavy_rmsd_to_xtb_A"] for e in vac), max(e["heavy_rmsd_to_xtb_A"] for e in vac)],
            "bond_rmsd_to_xtb_range_A": [min(e["bond_rmsd_to_xtb_A"] for e in vac), max(e["bond_rmsd_to_xtb_A"] for e in vac)],
        },
        "vacuum_md": {"max_bond_deviation_A": max(m["max_bond_deviation_any_frame_A"] for m in md_v),
                      "temperature_range_K": [min(m["temperature_K"] for m in md_v), max(m["temperature_K"] for m in md_v)]},
        "water": {
            "total_lincs_warnings": sum(w["lincs_warnings"] for w in wat),
            "max_bond_deviation_A": max(w["npt_500ps"]["max_bond_deviation_any_frame_A"] for w in wat),
            "temperature_range_K": [min(w["npt_temperature_K"] for w in wat), max(w["npt_temperature_K"] for w in wat)],
            "density_range_kg_m3": [min(w["npt_density_kg_m3"] for w in wat), max(w["npt_density_kg_m3"] for w in wat)],
            "max_ligand_rmsd_A": max(w["npt_500ps"]["heavy_rmsd_to_minimised_A"]["max"] for w in wat),
        },
        "swissparam_ester_angle": {
            "atoms_1based": spb["atoms_1based"],
            "theta0_swissparam_deg": spb["other_eq_deg"],
            "theta0_gaff2_deg": spb["ref_eq_deg"],
            "minimised_swissparam_deg": sp["largest_angle_deviation_values_deg"]["minimised"],
            "xtb_deg": sp["largest_angle_deviation_values_deg"]["xtb"],
        },
    }


def main():
    r = load()
    write_json(RESULTS / "summary.json", summary(r))
    for name, rows in tables(r).items():
        print(f"<!-- table: {name} -->")
        print("\n".join(rows))
        print()


if __name__ == "__main__":
    main()
