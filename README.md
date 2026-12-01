# Small-molecule ligand parameters for molecular dynamics: three licence-free routes compared

## What this is

After docking a ligand, the next step is usually to simulate the complex, and
that needs force-field parameters for the ligand. This repository takes five drug
molecules (celecoxib, ibuprofen, indomethacin, aspirin and caffeine; eight
species in all, because the three carboxylic acids are treated in both neutral
and anionic form) through the routes that
are open to someone without a commercial licence, and checks whether the
results agree and whether they can be simulated:

* **Route A — GAFF2 with AM1-BCC charges** (AmberTools `antechamber`/`sqm`,
  `parmchk2`, then `acpype` for GROMACS). Run for all eight species.
* **Route B — OpenFF Sage 2.2.1 with AM1-BCC charges** (OpenFF Toolkit and
  Interchange). Run for all eight species.
* **Route C — SwissParam** (web server, CHARMM-compatible). One archived
  server result, for neutral aspirin, is analysed. For every other molecule
  this route is a **documented procedure only**
  ([`docs/swissparam_procedure.md`](docs/swissparam_procedure.md)).
* **CGenFF** (ParamChem / cgenff.com). **Documented procedure only; not run**
  ([`docs/cgenff_procedure.md`](docs/cgenff_procedure.md)).

For every topology that was produced, the repository compares partial charges,
atom typing and bonded terms, minimises the isolated molecule and compares the
geometry with an independent GFN2-xTB reference, runs 500 ps of Langevin
dynamics in vacuum, and (routes A and B) runs 500 ps of NPT simulation in a
TIP3P water box. The whole pipeline is scripted (`run_all.sh`), and every
number below is read from a file in `results/` and checked against those files
by `tests/test_readme_numbers.py`.

Celecoxib links this work to two earlier repositories:
[cox2-celecoxib-redocking](https://github.com/Ishitta-Sarkar/cox2-celecoxib-redocking)
and [gromacs-cox2-md](https://github.com/Ishitta-Sarkar/gromacs-cox2-md), where
GAFF2/AM1-BCC parameters were used for the COX-2/celecoxib simulation.

## What was run here, and what was not

| Step | Status |
|---|---|
| 3D inputs from SMILES (`scripts/00_build_inputs.py`) | Executed |
| Route A, GAFF2/AM1-BCC (`scripts/01_gaff2_am1bcc.py`) | Executed, 8 molecules |
| Route B, Sage 2.2.1/AM1-BCC (`scripts/02_openff_sage.py`) | Executed, 8 molecules |
| Route C, SwissParam | One archived server result (neutral aspirin) imported and analysed (`scripts/03_swissparam_import.py`). No other submissions. Otherwise a documented procedure |
| CGenFF | **Not run.** Documented procedure only |
| GFN2-xTB reference geometries (`scripts/04_xtb_reference.py`) | Executed, 8 molecules |
| GROMACS checks: vacuum minimisation and 500 ps vacuum MD (`scripts/05_run_gromacs.py`) | Executed, 17 topologies (8 + 8 + 1) |
| GROMACS checks: TIP3P water box, minimisation, 100 ps NVT, 500 ps NPT | Executed for routes A and B (16 runs). Not run for the SwissParam topology (see below) |
| Parameter comparison, analysis, AM1-BCC conformer test, figures (`scripts/06`–`10`) | Executed |
| Tests (`tests/`), including `grompp` on every committed topology | Executed, all passing |
| Continuous integration on GitHub (`.github/workflows/tests.yml`) | Defined; first run on GitHub passed (38 s) |

Everything was run on one Linux machine with 8 CPU cores and no GPU. Software
versions are pinned in `environment.yml` (AmberTools 26.0, acpype 2026.10.15,
OpenFF Toolkit 0.19.0, OpenFF Interchange 0.5.5, openff-forcefields 2026.11.0,
RDKit 2026.09.2, GROMACS 2026.3, xtb 6.7.1).

## Molecules

SMILES strings are in `ligands.csv`, with the reason each molecule was chosen.
Formulas of the neutral parents were checked against PubChem.

| Choice | Why |
|---|---|
| celecoxib | COX-2 inhibitor used in the linked docking and MD work; sulfonamide, CF₃, N-aryl pyrazole |
| ibuprofen (S) | flexible alkyl chain, one stereocentre, carboxylic acid; PubChem 3672 is the racemate, the S enantiomer was built |
| indomethacin | N-acyl indole, aryl chloride, methoxy ether, carboxylic acid |
| aspirin | small aryl ester next to a carboxylic acid; the one molecule with a SwissParam result |
| caffeine | non-NSAID control: fused purine, several nitrogen types, nothing ionisable near pH 7.4 |

The three acids are expected to be deprotonated at pH 7.4, so each is
parameterised both as the neutral acid and as the carboxylate (net charge −1).
This also tests that each route handles a net charge.

## Methods

**Inputs.** Each SMILES was read with RDKit, hydrogens were added, one
conformer was embedded with ETKDGv3 (fixed seed, recorded in
`results/inputs.json`) and optimised with MMFF94. The resulting
`inputs/<molecule>.sdf` files are the single starting point for every route,
so differences between routes are not differences in input geometry.

**Route A (GAFF2/AM1-BCC).** `antechamber -c bcc -at gaff2` (AM1 optimisation
and AM1-BCC charges in `sqm`), `parmchk2 -s gaff2` for missing bonded terms
(none were flagged for revision for any molecule), and `acpype -c user` to
write GROMACS files while keeping the antechamber charges. Output:
`params/gaff2/<molecule>/` (mol2 with charges, frcmod, GROMACS itp and gro).

**Route B (OpenFF Sage 2.2.1/AM1-BCC).** AM1-BCC charges from the OpenFF
Toolkit's AmberTools backend, computed on the same input conformer; parameters
from `openff_unconstrained-2.2.1.offxml` (the unconstrained file keeps
harmonic X–H bonds, and constraints are set in the `.mdp` files for both
routes); export with OpenFF Interchange. Output: `params/openff/<molecule>/`
(GROMACS top and gro, and the SMIRNOFF parameter ids that were applied).

**Route C (SwissParam, aspirin only).** The archived server output is in
`params/swissparam/aspirin_neutral/server_output/`, unchanged, with SHA-256
checksums. Its provenance is described in
[`params/swissparam/aspirin_neutral/PROVENANCE.md`](params/swissparam/aspirin_neutral/PROVENANCE.md):
every file carries a SwissParam header stamped 22 October 2026, the input was
the SMILES of neutral aspirin, and it is a single submission. The atom order
was mapped onto `inputs/aspirin_neutral.sdf` by substructure matching
(`atom_map.json`), and the GROMACS checks start from the shared input
conformer, not from the server's coordinates.

**Reference geometry.** Each input conformer was optimised with GFN2-xTB in
the gas phase (`xtb --opt tight`); the structures are in `reference/xtb/`.
xTB is used only as an independent yardstick for the minimised geometries. For
the anions a gas-phase reference is a rough one, because the carboxylate is
not screened by solvent.

**Comparisons (`scripts/06_compare_parameters.py`).** Per-atom charges from
routes A and B, from RDKit's MMFF94 and Gasteiger schemes, and from SwissParam
for aspirin; total charge of every topology; GAFF2 atom types against Sage
parameter ids; numbers of bonded terms; and, for every bond and angle, the
difference in equilibrium value and the ratio of force constants between
route B (and SwissParam) and route A.

**AM1-BCC conformer test (`scripts/08_am1bcc_conformer_sensitivity.py`).** Up
to five extra conformers per molecule (ETKDGv3, pruned at 0.5 Å heavy-atom
RMSD, MMFF94-optimised) were each charged with `antechamber -c bcc` as in
route A, and the spread of every atom's charge was recorded. antechamber
optimises each structure with AM1 before computing charges, so conformers that
relax to the same AM1 minimum give the same charges.

**GROMACS checks (`scripts/05_run_gromacs.py`, `mdp/`).**
- *Vacuum:* one molecule in an 8 nm box with a 3.0 nm plain cut-off and no
  potential modifiers, so every intramolecular pair is inside the cut-off and
  no periodic image is. Conjugate-gradient minimisation to a maximum force
  below 10 kJ mol⁻¹ nm⁻¹, then 500 ps of Langevin (`sd`) dynamics at 300 K
  with a 1 fs step and no constraints. The SwissParam topology was run with
  the CHARMM `[ defaults ]` line (1-4 scaling 1.0/1.0) and its own
  `[ pairtypes ]`; routes A and B with the AMBER-style 0.5/0.8333 scaling.
- *Water (routes A and B):* rhombic dodecahedron with 1.2 nm between ligand and
  box edge, TIP3P water and the AMBER99SB-ILDN ion parameters from the
  GROMACS distribution, one Na⁺ for each anion; steepest-descent minimisation,
  100 ps NVT and 500 ps NPT (V-rescale 300 K, C-rescale 1 bar), 2 fs step,
  bonds to hydrogen constrained with LINCS, PME electrostatics, 1.0 nm
  cut-offs. Ligand coordinates were saved every 2 ps.
- The SwissParam topology was not run in water, because it should be combined
  with CHARMM-family water and ions and no CHARMM36 port is installed here.
  Mixing it with the AMBER-family TIP3P set-up used for routes A and B would
  not be a fair test.

**Analysis (`scripts/07_analyse_gromacs.py`).** Heavy-atom RMSD after optimal
superposition; RMS deviation of heavy-atom bond lengths and bond angles from
the xTB structure; per-frame heavy-atom RMSD to the minimised structure; the
largest deviation of any heavy-atom bond from its xTB length in any frame;
mean temperature and density from `gmx energy`; and a count of LINCS warnings
in the run logs. Molecules were made whole with `gmx trjconv -pbc mol` before
any geometry was measured.

## Results

### 1. Molecules (`results/inputs.json`)

| Molecule | PubChem CID | Formula | Atoms | Net charge | Rotatable bonds |
|---|---|---|---|---|---|
| `celecoxib` | 2662 | C17H14F3N3O2S | 40 | 0 | 4 |
| `ibuprofen_neutral` | 3672 | C13H18O2 | 33 | 0 | 4 |
| `ibuprofen_anion` | 3672 | C13H17O2- | 32 | -1 | 4 |
| `indomethacin_neutral` | 3715 | C19H16ClNO4 | 41 | 0 | 4 |
| `indomethacin_anion` | 3715 | C19H15ClNO4- | 40 | -1 | 4 |
| `aspirin_neutral` | 2244 | C9H8O4 | 21 | 0 | 2 |
| `aspirin_anion` | 2244 | C9H7O4- | 20 | -1 | 2 |
| `caffeine` | 2519 | C8H10N4O2 | 24 | 0 | 0 |

### 2. Partial charges (`results/charges.json`, `results/am1bcc_conformer_sensitivity.json`)

Every topology carries exactly the intended net charge (0 or −1; checked by
`tests/test_topologies.py`).

| Molecule | A vs B (RMSD / max, e) | A vs MMFF94 (RMSD, e) | A vs Gasteiger (RMSD, e) | Spread over conformers (max range, e) |
|---|---|---|---|---|
| `celecoxib` | 0.0001 / 0.0005 | 0.153 | 0.300 | 0.001 (5 conformers) |
| `ibuprofen_neutral` | 0.0005 / 0.0029 | 0.073 | 0.096 | 0.007 (3 conformers) |
| `ibuprofen_anion` | 0.0003 / 0.0019 | 0.065 | 0.179 | 0.037 (5 conformers) |
| `indomethacin_neutral` | 0.0003 / 0.0020 | 0.140 | 0.135 | 0.054 (5 conformers) |
| `indomethacin_anion` | 0.0002 / 0.0010 | 0.131 | 0.191 | 0.077 (5 conformers) |
| `aspirin_neutral` | 0.0000 / 0.0000 | 0.090 | 0.170 | 0.000 (3 conformers) |
| `aspirin_anion` | 0.0000 / 0.0000 | 0.075 | 0.251 | 0.000 (3 conformers) |
| `caffeine` | 0.0032 / 0.0130 | 0.143 | 0.255 | 0.001 (2 conformers) |

- **Routes A and B give the same AM1-BCC charges** when they start from the
  same conformer: the largest per-atom difference over all eight species is
  0.013 e (caffeine), and the largest per-molecule RMSD is 0.0032 e. Both call
  the same `sqm` AM1-BCC implementation, so this is a consistency check of the
  two tool chains rather than independent agreement.
- **The cheap charge models do not agree with AM1-BCC.** Per-molecule RMSDs
  against AM1-BCC are 0.065–0.153 e for MMFF94 and 0.096–0.300 e for
  Gasteiger ([`figures/charges_am1bcc_vs_mmff94_gasteiger.png`](figures/charges_am1bcc_vs_mmff94_gasteiger.png)).
- **The SwissParam charges for aspirin are MMFF94 charges.** They match RDKit's
  MMFF94 charges for the same molecule exactly (largest difference 0.0 e) and
  differ from AM1-BCC by an RMSD of 0.0905 e
  ([`figures/aspirin_charges_three_models.png`](figures/aspirin_charges_three_models.png)).
  This agrees with the SwissParam documentation for its MMFF-based approach.
- **Conformer dependence of AM1-BCC was small for this set.** The largest
  spread of any atom's charge across conformers was 0.077 e
  (`indomethacin_anion`); for aspirin the extra conformers relaxed to the same
  AM1 minimum and gave identical charges.

### 3. Atom typing and bonded terms (`results/atom_types.json`, `results/topology_counts.json`, `results/bonded_parameter_comparison.json`)

GAFF2 assigns named atom types (for example `ca`, `cc`, `cd`, `nc`, `na`,
`sy`, `n8` in celecoxib); Sage assigns parameters directly from SMIRNOFF
substructure patterns, so it has parameter ids instead of atom types; the
SwissParam aspirin file uses MMFF94 type symbols. All routes produce the same
bonds, angles and 1-4 pairs, because these follow from the connectivity. They
differ in how torsions are expanded: Sage writes three improper terms for each
improper centre, and the number of Fourier terms per proper dihedral differs
between force fields.

| Molecule | Route | Bonds | Angles | Proper dihedral terms | Improper terms | 1-4 pairs |
|---|---|---|---|---|---|---|
| `celecoxib` | A | 42 | 70 | 96 | 16 | 85 |
| `celecoxib` | B | 42 | 70 | 102 | 51 | 85 |
| `ibuprofen_neutral` | A | 33 | 58 | 88 | 7 | 77 |
| `ibuprofen_neutral` | B | 33 | 58 | 83 | 21 | 77 |
| `ibuprofen_anion` | A | 32 | 57 | 88 | 7 | 75 |
| `ibuprofen_anion` | B | 32 | 57 | 82 | 21 | 75 |
| `indomethacin_neutral` | A | 43 | 71 | 106 | 17 | 86 |
| `indomethacin_neutral` | B | 43 | 71 | 113 | 51 | 86 |
| `indomethacin_anion` | A | 42 | 70 | 105 | 17 | 84 |
| `indomethacin_anion` | B | 42 | 70 | 114 | 51 | 84 |
| `aspirin_neutral` | A | 21 | 32 | 46 | 8 | 37 |
| `aspirin_neutral` | B | 21 | 32 | 47 | 24 | 37 |
| `aspirin_neutral` | C | 21 | 32 | 56 | 10 | 37 |
| `aspirin_anion` | A | 20 | 31 | 43 | 8 | 35 |
| `aspirin_anion` | B | 20 | 31 | 44 | 24 | 35 |
| `caffeine` | A | 25 | 43 | 54 | 8 | 46 |
| `caffeine` | B | 25 | 43 | 85 | 24 | 46 |

Equilibrium values, Sage minus GAFF2, over all bonds and angles of each
molecule ([`figures/bonded_parameter_differences.png`](figures/bonded_parameter_differences.png)):

| Molecule | Bonds: mean / max abs. difference in b0 (Å) | Angles: mean / max abs. difference in θ0 (°) |
|---|---|---|
| `celecoxib` | 0.0051 / 0.0399 | 1.42 / 12.57 |
| `ibuprofen_neutral` | 0.0022 / 0.0058 | 0.87 / 7.35 |
| `ibuprofen_anion` | 0.0045 / 0.0410 | 0.78 / 6.55 |
| `indomethacin_neutral` | 0.0044 / 0.0332 | 2.09 / 16.16 |
| `indomethacin_anion` | 0.0061 / 0.0410 | 2.03 / 16.16 |
| `aspirin_neutral` | 0.0035 / 0.0229 | 1.43 / 9.29 |
| `aspirin_anion` | 0.0071 / 0.0410 | 1.31 / 9.29 |
| `caffeine` | 0.0059 / 0.0154 | 2.14 / 9.99 |

Bond lengths agree to within 0.041 Å everywhere. Mean angle differences are
0.78–2.14°, but single angles differ by up to 16.16°. For celecoxib,
indomethacin and caffeine the largest difference is an angle inside a
five-membered ring, where θ0 is a generic value and the realised angle is set
mostly by ring closure; for ibuprofen and aspirin it is an angle at a carbonyl
carbon.

### 4. Minimised geometry in vacuum (`results/validation.json`)

All 17 minimisations reached a maximum force below 10 kJ mol⁻¹ nm⁻¹ (largest
final value 9.95). Compared with the GFN2-xTB structures, heavy-atom RMSDs were
0.043–0.508 Å and bond-length RMSDs 0.0164–0.0539 Å
([`figures/minimised_geometry_vs_xtb.png`](figures/minimised_geometry_vs_xtb.png)).
Neither route was closer to xTB in heavy-atom RMSD for every molecule. In both
routes the largest bond-length and bond-angle deviations are for the aspirin
carboxylate, which is at least partly a limitation of a gas-phase reference
for a carboxylate.

| Molecule | Route | Steps | Final max. force (kJ mol⁻¹ nm⁻¹) | Heavy-atom RMSD to input (Å) | Heavy-atom RMSD to xTB (Å) | Bond RMSD to xTB (Å) | Angle RMSD to xTB (°) |
|---|---|---|---|---|---|---|---|
| `celecoxib` | A | 304 | 9.80 | 0.301 | 0.150 | 0.0275 | 2.41 |
| `celecoxib` | B | 484 | 7.63 | 0.475 | 0.482 | 0.0380 | 2.81 |
| `ibuprofen_neutral` | A | 84 | 9.18 | 0.126 | 0.173 | 0.0204 | 1.50 |
| `ibuprofen_neutral` | B | 111 | 9.36 | 0.073 | 0.121 | 0.0242 | 2.48 |
| `ibuprofen_anion` | A | 68 | 8.79 | 0.171 | 0.380 | 0.0372 | 2.92 |
| `ibuprofen_anion` | B | 50 | 9.95 | 0.043 | 0.386 | 0.0399 | 3.75 |
| `indomethacin_neutral` | A | 169 | 6.76 | 0.301 | 0.198 | 0.0217 | 1.79 |
| `indomethacin_neutral` | B | 618 | 9.95 | 0.288 | 0.234 | 0.0252 | 2.64 |
| `indomethacin_anion` | A | 121 | 9.66 | 0.180 | 0.197 | 0.0332 | 2.17 |
| `indomethacin_anion` | B | 143 | 9.79 | 0.213 | 0.257 | 0.0394 | 3.00 |
| `aspirin_neutral` | A | 69 | 8.17 | 0.085 | 0.281 | 0.0186 | 1.94 |
| `aspirin_neutral` | B | 128 | 9.21 | 0.102 | 0.371 | 0.0211 | 3.77 |
| `aspirin_neutral` | C | 86 | 7.44 | 0.047 | 0.335 | 0.0164 | 3.16 |
| `aspirin_anion` | A | 233 | 9.86 | 0.148 | 0.508 | 0.0539 | 4.23 |
| `aspirin_anion` | B | 76 | 9.73 | 0.084 | 0.499 | 0.0539 | 5.07 |
| `caffeine` | A | 23 | 9.28 | 0.031 | 0.043 | 0.0221 | 2.01 |
| `caffeine` | B | 32 | 7.95 | 0.069 | 0.080 | 0.0293 | 4.94 |

**SwissParam ester angle.** In the SwissParam aspirin topology the
C(=O)–O–C(aryl) angle of the ester (atoms 2, 4, 5 in `inputs/aspirin_neutral.sdf`)
has θ0 = 95.3°, against 121.29° in GAFF2. After minimisation this angle is
108.5°, against 119.3° in the xTB structure. It is the largest angle error of
any route for aspirin, and it is worth checking in any SwissParam output for an
aryl ester before use.

### 5. Dynamics (`results/validation.json`)

In vacuum (500 ps, 17 runs) mean temperatures were 298.2–306.0 K and no
heavy-atom bond moved more than 0.271 Å from its xTB length in any saved
frame.

In water (500 ps NPT, 16 runs) there were 0 LINCS warnings in total, mean
temperatures were 299.4–300.5 K and mean densities 983.4–991.7 kg m⁻³. The
largest bond deviation in any frame was 0.253 Å and the largest ligand
heavy-atom RMSD to the minimised structure was 2.18 Å. RMSDs of 1–2 Å for the
flexible molecules come from rotation about single bonds (the traces jump
between levels rather than drift), while rigid caffeine stays below 0.35 Å
([`figures/md_rmsd.png`](figures/md_rmsd.png); the SwissParam vacuum trace for
aspirin is the green dotted line).

| Molecule | Route | Waters | Na⁺ | Mean T (K) | Mean density (kg m⁻³) | LINCS warnings | Ligand RMSD, mean / max (Å) | Largest bond deviation (Å) |
|---|---|---|---|---|---|---|---|---|
| `celecoxib` | A | 1000 | 0 | 300.1 | 991.1 | 0 | 1.38 / 1.75 | 0.170 |
| `celecoxib` | B | 1000 | 0 | 299.9 | 989.5 | 0 | 1.15 / 1.54 | 0.222 |
| `ibuprofen_neutral` | A | 875 | 0 | 300.1 | 983.4 | 0 | 1.11 / 1.80 | 0.139 |
| `ibuprofen_neutral` | B | 875 | 0 | 299.4 | 985.0 | 0 | 1.21 / 1.74 | 0.171 |
| `ibuprofen_anion` | A | 932 | 1 | 299.7 | 989.4 | 0 | 1.03 / 1.77 | 0.212 |
| `ibuprofen_anion` | B | 932 | 1 | 299.8 | 986.1 | 0 | 0.83 / 1.30 | 0.244 |
| `indomethacin_neutral` | A | 1206 | 0 | 300.0 | 986.5 | 0 | 0.54 / 1.61 | 0.144 |
| `indomethacin_neutral` | B | 1206 | 0 | 300.1 | 987.3 | 0 | 0.90 / 1.80 | 0.146 |
| `indomethacin_anion` | A | 1184 | 1 | 300.1 | 991.2 | 0 | 1.00 / 2.18 | 0.216 |
| `indomethacin_anion` | B | 1184 | 1 | 300.0 | 990.5 | 0 | 1.07 / 1.89 | 0.228 |
| `aspirin_neutral` | A | 745 | 0 | 300.1 | 987.1 | 0 | 0.71 / 1.32 | 0.121 |
| `aspirin_neutral` | B | 742 | 0 | 300.2 | 988.6 | 0 | 0.32 / 0.56 | 0.138 |
| `aspirin_anion` | A | 744 | 1 | 299.9 | 990.4 | 0 | 0.70 / 1.27 | 0.253 |
| `aspirin_anion` | B | 743 | 1 | 300.2 | 991.7 | 0 | 0.82 / 0.92 | 0.225 |
| `caffeine` | A | 699 | 0 | 300.5 | 988.4 | 0 | 0.15 / 0.30 | 0.149 |
| `caffeine` | B | 699 | 0 | 300.2 | 988.1 | 0 | 0.17 / 0.34 | 0.174 |

"Largest bond deviation" is measured against the gas-phase xTB bond length,
so it includes thermal vibration.

None of the parameter sets blew up or distorted the molecules on this
timescale. That is the only claim made here: 500 ps per molecule says nothing
about conformational populations, hydration free energies or binding.

### 6. Time to generate parameters (`results/timings_gaff2.json`, `results/timings_openff.json`)

Single runs, wall-clock seconds. The AM1-BCC step accounts for almost all of
the time in both routes
([`figures/timing_and_conformer_sensitivity.png`](figures/timing_and_conformer_sensitivity.png),
which also plots the conformer test from section 2).

| Molecule | Route A total (s) | of which antechamber/sqm (s) | Route B total (s) | of which AM1-BCC (s) |
|---|---|---|---|---|
| `celecoxib` | 42.65 | 41.87 | 26.31 | 26.22 |
| `ibuprofen_neutral` | 8.00 | 7.63 | 19.53 | 19.50 |
| `ibuprofen_anion` | 10.46 | 10.09 | 11.41 | 11.38 |
| `indomethacin_neutral` | 36.83 | 36.44 | 45.62 | 45.59 |
| `indomethacin_anion` | 42.97 | 42.58 | 53.80 | 53.77 |
| `aspirin_neutral` | 3.55 | 3.24 | 4.52 | 4.49 |
| `aspirin_anion` | 2.79 | 2.47 | 2.15 | 2.12 |
| `caffeine` | 1.05 | 0.71 | 5.38 | 5.35 |

The SwissParam and CGenFF routes run on remote servers, so their times depend
on the queue and are not comparable.

## Limitations

- Eight molecules is a small, hand-picked set. The results show how the routes
  behave on these molecules; they are not a benchmark of the force fields.
- The geometry reference is GFN2-xTB in the gas phase, not a higher-level
  quantum-chemical method, and it is a weak reference for the anions.
- One conformer per molecule was used for the route comparison. The conformer
  test covers AM1-BCC charges only, not geometry or energies.
- The MD runs are single 500 ps replicas. They show the parameters are usable;
  they do not validate conformational preferences, solvation free energies or
  binding.
- No torsion scans or fits against quantum-chemical data were done, and no
  parameter was refitted.
- SwissParam: one archived result for one molecule, tested in vacuum only.
  CGenFF: not run at all. Neither is a result for the other molecules.
- Protonation states were set by hand from known pKa values (neutral and
  carboxylate forms for the three acids); no pKa prediction was run.

## How to rerun

```bash
conda env create -f environment.yml
conda activate ligand-params
./run_all.sh                     # a little over an hour on 8 CPU cores, most of it MD
python -m pytest -q tests        # tests only (also run at the end of run_all.sh)
```

`LIGPARAM_WORK` sets the scratch directory for raw MD output (default
`./work`, which is git-ignored); `NTOMP` sets the threads for the water-box
runs. Individual steps can be run on their own; for example
`python scripts/01_gaff2_am1bcc.py celecoxib` re-parameterises one molecule
without touching the stored timings. To parameterise your own ligand, add a
row to `ligands.csv` with its SMILES and net charge.

To use a route A topology in a protein simulation, include the
`[ atomtypes ]` block of `params/gaff2/<molecule>/<molecule>_gaff2.itp` after
the AMBER force field and before any `[ moleculetype ]`, as in
[gromacs-cox2-md](https://github.com/Ishitta-Sarkar/gromacs-cox2-md).
`scripts/topology_tools.py` has small helpers for splitting and recombining
the topology files of all three routes.

## Repository layout

```
ligands.csv                 molecules, SMILES, net charges, reasons
inputs/                     3D input conformers (SDF)
params/gaff2/               route A: mol2 with AM1-BCC charges, frcmod, GROMACS itp/gro
params/openff/              route B: GROMACS top/gro, SMIRNOFF parameter ids
params/swissparam/          route C: archived SwissParam output for aspirin, provenance, atom map
reference/xtb/              GFN2-xTB reference geometries
mdp/                        GROMACS run parameters
scripts/                    00–10, run in order by run_all.sh
results/                    every number quoted in this README (JSON)
figures/                    figures made from results/ by scripts/09_figures.py
docs/                       SwissParam and CGenFF procedures
tests/                      unit tests, topology checks, grompp checks, README number checks
```

## References

- Wang, J. et al. Development and testing of a general amber force field.
  *J. Comput. Chem.* 25, 1157–1174 (2004). doi:10.1002/jcc.20035
- Jakalian, A., Bush, B. L., Jack, D. B. and Bayly, C. I. Fast, efficient
  generation of high-quality atomic charges. AM1-BCC model: I. Method.
  *J. Comput. Chem.* 21, 132–146 (2000).
  doi:10.1002/(SICI)1096-987X(20000130)21:2<132::AID-JCC5>3.0.CO;2-P
- Jakalian, A., Jack, D. B. and Bayly, C. I. Fast, efficient generation of
  high-quality atomic charges. AM1-BCC model: II. Parameterization and
  validation. *J. Comput. Chem.* 23, 1623–1641 (2002). doi:10.1002/jcc.10128
- Case, D. A. et al. AmberTools. *J. Chem. Inf. Model.* 63, 6183–6191 (2023).
  doi:10.1021/acs.jcim.3c01153
- Sousa da Silva, A. W. and Vranken, W. F. ACPYPE: AnteChamber PYthon Parser
  interfacE. *BMC Res. Notes* 5, 367 (2012). doi:10.1186/1756-0500-5-367
- Boothroyd, S. et al. Development and benchmarking of Open Force Field 2.0.0:
  the Sage small molecule force field. *J. Chem. Theory Comput.* 19,
  3251–3275 (2023). doi:10.1021/acs.jctc.3c00039
- Bugnon, M. et al. SwissParam 2023: a modern web-based tool for efficient
  small molecule parametrization. *J. Chem. Inf. Model.* 63, 6469–6475 (2023).
  doi:10.1021/acs.jcim.3c01053
- Zoete, V., Cuendet, M. A., Grosdidier, A. and Michielin, O. SwissParam: a
  fast force field generation tool for small organic molecules.
  *J. Comput. Chem.* 32, 2359–2368 (2011). doi:10.1002/jcc.21816
- Yesselman, J. D., Price, D. J., Knight, J. L. and Brooks, C. L. MATCH: an
  atom-typing toolset for molecular mechanics force fields. *J. Comput. Chem.*
  33, 189–202 (2012). doi:10.1002/jcc.21963
- Vanommeslaeghe, K. et al. CHARMM general force field: a force field for
  drug-like molecules compatible with the CHARMM all-atom additive biological
  force fields. *J. Comput. Chem.* 31, 671–690 (2010). doi:10.1002/jcc.21367
- Vanommeslaeghe, K. and MacKerell, A. D. Automation of the CHARMM General
  Force Field (CGenFF) I: bond perception and atom typing. *J. Chem. Inf.
  Model.* 52, 3144–3154 (2012). doi:10.1021/ci300363c
- Vanommeslaeghe, K., Raman, E. P. and MacKerell, A. D. Automation of the
  CHARMM General Force Field (CGenFF) II: assignment of bonded parameters and
  partial atomic charges. *J. Chem. Inf. Model.* 52, 3155–3168 (2012).
  doi:10.1021/ci3003649
- Halgren, T. A. Merck molecular force field. I. Basis, form, scope,
  parameterization, and performance of MMFF94. *J. Comput. Chem.* 17, 490–519
  (1996). doi:10.1002/(SICI)1096-987X(199604)17:5/6<490::AID-JCC1>3.0.CO;2-P
- Gasteiger, J. and Marsili, M. Iterative partial equalization of orbital
  electronegativity — a rapid access to atomic charges. *Tetrahedron* 36,
  3219–3228 (1980). doi:10.1016/0040-4020(80)80168-2
- Riniker, S. and Landrum, G. A. Better informed distance geometry: using what
  we know to improve conformation generation. *J. Chem. Inf. Model.* 55,
  2562–2574 (2015). doi:10.1021/acs.jcim.5b00654
- Bannwarth, C., Ehlert, S. and Grimme, S. GFN2-xTB — an accurate and broadly
  parametrized self-consistent tight-binding quantum chemical method.
  *J. Chem. Theory Comput.* 15, 1652–1671 (2019). doi:10.1021/acs.jctc.8b01176
- Abraham, M. J. et al. GROMACS: high performance molecular simulations
  through multi-level parallelism from laptops to supercomputers. *SoftwareX*
  1–2, 19–25 (2015). doi:10.1016/j.softx.2015.06.001
- Jorgensen, W. L. et al. Comparison of simple potential functions for
  simulating liquid water. *J. Chem. Phys.* 79, 926–935 (1983).
  doi:10.1063/1.445869
- Lindorff-Larsen, K. et al. Improved side-chain torsion potentials for the
  Amber ff99SB protein force field. *Proteins* 78, 1950–1958 (2010).
  doi:10.1002/prot.22711 (source of the ion parameters used in the water boxes)
