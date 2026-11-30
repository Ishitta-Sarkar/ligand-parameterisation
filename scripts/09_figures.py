"""Figures from the files in results/. Nothing here recomputes a result."""
import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

from common import FIGURES, RESULTS, ligands, read_json

ROUTE_LABEL = {"gaff2": "A: GAFF2/AM1-BCC", "openff": "B: Sage 2.2.1/AM1-BCC", "swissparam": "C: SwissParam"}
ROUTE_COLOUR = {"gaff2": "#1f77b4", "openff": "#d62728", "swissparam": "#2ca02c"}
ELEM_COLOUR = {"C": "#555555", "H": "#bbbbbb", "N": "#1f4fbf", "O": "#d62728", "S": "#c9a400", "F": "#2ca02c",
               "Cl": "#17becf"}
IDS = [l["id"] for l in ligands()]


def save(fig, name):
    FIGURES.mkdir(exist_ok=True)
    fig.tight_layout()
    fig.savefig(FIGURES / name, dpi=150)
    plt.close(fig)


def charges():
    c = read_json(RESULTS / "charges.json")
    fig, axes = plt.subplots(1, 2, figsize=(10, 4.6), sharey=True)
    for ax, key, label in ((axes[0], "rdkit_mmff94", "MMFF94 charge (e)"),
                           (axes[1], "rdkit_gasteiger", "Gasteiger charge (e)")):
        for lid in IDS:
            d = c[lid]
            for e, x, y in zip(d["elements"], d["per_atom"][key], d["per_atom"]["gaff2_am1bcc"]):
                ax.scatter(x, y, s=12, color=ELEM_COLOUR.get(e, "k"), alpha=0.7, lw=0)
        lim = [-1.0, 1.4]
        ax.plot(lim, lim, "k--", lw=0.8)
        ax.set_xlim(lim)
        ax.set_ylim(lim)
        ax.set_xlabel(label)
        r = np.mean([c[l]["comparisons"][f"gaff2_am1bcc_vs_{key.split('_')[1]}"]["rmsd_e"] for l in IDS])
        ax.set_title(f"mean per-molecule RMSD {r:.3f} e")
    axes[0].set_ylabel("AM1-BCC charge, route A (e)")
    for e, col in ELEM_COLOUR.items():
        axes[1].scatter([], [], color=col, label=e, s=20)
    axes[1].legend(loc="lower right", fontsize=8, ncol=2)
    save(fig, "charges_am1bcc_vs_mmff94_gasteiger.png")

    sp = c["aspirin_neutral"]["per_atom"]
    fig, ax = plt.subplots(figsize=(8, 3.6))
    x = np.arange(len(sp["gaff2_am1bcc"]))
    w = 0.27
    ax.bar(x - w, sp["gaff2_am1bcc"], w, label="AM1-BCC (routes A and B)", color=ROUTE_COLOUR["gaff2"])
    ax.bar(x, sp["swissparam"], w, label="SwissParam", color=ROUTE_COLOUR["swissparam"])
    ax.bar(x + w, sp["rdkit_mmff94"], w, label="MMFF94 (RDKit)", color="#999999")
    ax.set_xticks(x, [f"{e}{i + 1}" for i, e in enumerate(c["aspirin_neutral"]["elements"])], fontsize=7)
    ax.axhline(0, color="k", lw=0.6)
    ax.set_ylabel("partial charge (e)")
    ax.set_title("Neutral aspirin: per-atom charges")
    ax.legend(fontsize=8)
    save(fig, "aspirin_charges_three_models.png")


def bonded():
    b = read_json(RESULTS / "bonded_parameter_comparison.json")["ligands"]
    import topology_tools as tt
    from common import PARAMS
    db, da = [], []
    for lid in IDS:
        g = tt.harmonic_terms(PARAMS / "gaff2" / lid / f"{lid}_gaff2.itp")
        s = tt.harmonic_terms(PARAMS / "openff" / lid / f"{lid}_sage.top")
        db += [(s[0][k][0] - g[0][k][0]) * 10 for k in g[0]]
        da += [s[1][k][0] - g[1][k][0] for k in g[1]]
    fig, axes = plt.subplots(1, 2, figsize=(10, 3.8))
    axes[0].hist(db, bins=40, color="#444444")
    axes[0].set_xlabel("Sage − GAFF2 equilibrium bond length (Å)")
    axes[1].hist(da, bins=40, color="#444444")
    axes[1].set_xlabel("Sage − GAFF2 equilibrium angle (degrees)")
    for ax in axes:
        ax.set_ylabel("number of terms")
    axes[0].set_title(f"{len(db)} bonds, 8 molecules")
    axes[1].set_title(f"{len(da)} angles, 8 molecules")
    save(fig, "bonded_parameter_differences.png")


def geometry():
    v = read_json(RESULTS / "validation.json")
    metrics = (("heavy_rmsd_to_xtb_A", "heavy-atom RMSD to xTB (Å)"),
               ("bond_rmsd_to_xtb_A", "bond-length RMSD to xTB (Å)"),
               ("angle_rmsd_to_xtb_deg", "bond-angle RMSD to xTB (°)"))
    fig, axes = plt.subplots(1, 3, figsize=(13, 4))
    x = np.arange(len(IDS))
    for ax, (m, label) in zip(axes, metrics):
        for k, r in enumerate(("gaff2", "openff", "swissparam")):
            vals = [v.get(f"{r}/{l}", {}).get("vacuum_minimisation", {}).get(m, np.nan) for l in IDS]
            ax.bar(x + (k - 1) * 0.28, vals, 0.28, color=ROUTE_COLOUR[r], label=ROUTE_LABEL[r])
        ax.set_xticks(x, IDS, rotation=60, ha="right", fontsize=8)
        ax.set_ylabel(label)
    axes[0].legend(fontsize=8)
    fig.suptitle("Vacuum-minimised geometry against the GFN2-xTB reference")
    save(fig, "minimised_geometry_vs_xtb.png")


def md_traces():
    v = read_json(RESULTS / "validation.json")
    fig, axes = plt.subplots(2, 4, figsize=(14, 6), sharey=True)
    for ax, lid in zip(axes.flat, IDS):
        for r in ("gaff2", "openff", "swissparam"):
            d = v.get(f"{r}/{lid}")
            if not d:
                continue
            s = d["vacuum_md_500ps"]["rmsd_series_A"]
            ax.plot(np.arange(len(s)), s, color=ROUTE_COLOUR[r], lw=0.6, alpha=0.5, ls=":")
            if "water" in d:
                s = d["water"]["npt_500ps"]["rmsd_series_A"]
                ax.plot(np.arange(len(s)) * 2, s, color=ROUTE_COLOUR[r], lw=0.9, label=ROUTE_LABEL[r])
        ax.set_title(lid, fontsize=9)
        ax.set_xlabel("time (ps)")
    for ax in axes[:, 0]:
        ax.set_ylabel("heavy-atom RMSD to\nminimised structure (Å)")
    axes[0, 0].legend(fontsize=7)
    fig.suptitle("Ligand heavy-atom RMSD: water NPT (solid) and vacuum Langevin (dotted), 500 ps each")
    save(fig, "md_rmsd.png")


def timing_and_conformers():
    ta = read_json(RESULTS / "timings_gaff2.json")["ligands"]
    tb = read_json(RESULTS / "timings_openff.json")["ligands"]
    cs = read_json(RESULTS / "am1bcc_conformer_sensitivity.json")
    fig, axes = plt.subplots(1, 2, figsize=(12, 4))
    x = np.arange(len(IDS))
    axes[0].bar(x - 0.2, [ta[l]["total_s"] for l in IDS], 0.4, color=ROUTE_COLOUR["gaff2"], label=ROUTE_LABEL["gaff2"])
    axes[0].bar(x + 0.2, [tb[l]["total_s"] for l in IDS], 0.4, color=ROUTE_COLOUR["openff"], label=ROUTE_LABEL["openff"])
    axes[0].set_ylabel("wall-clock time (s)")
    axes[0].set_title("Parameter generation time (AM1-BCC dominates)")
    axes[0].legend(fontsize=8)
    axes[1].bar(x, [cs[l]["max_per_atom_range_e"] for l in IDS], 0.5, color="#777777", label="largest per-atom range")
    axes[1].bar(x, [cs[l]["mean_per_atom_sd_e"] for l in IDS], 0.3, color="#1f77b4", label="mean per-atom SD")
    axes[1].set_ylabel("charge (e)")
    axes[1].set_title("AM1-BCC spread across conformers")
    axes[1].legend(fontsize=8)
    for ax in axes:
        ax.set_xticks(x, IDS, rotation=60, ha="right", fontsize=8)
    save(fig, "timing_and_conformer_sensitivity.png")


if __name__ == "__main__":
    charges()
    bonded()
    geometry()
    md_traces()
    timing_and_conformers()
