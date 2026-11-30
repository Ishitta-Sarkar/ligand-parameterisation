# SwissParam: how to submit a ligand and use the output in GROMACS

**Status in this repository: documented procedure.** Only one SwissParam
output is used here: a single submission of neutral aspirin as a SMILES
string, returned by the server on 22 October 2026 (time stamp in every file
header; see `params/swissparam/aspirin_neutral/PROVENANCE.md`). It is stored unmodified in
`params/swissparam/aspirin_neutral/server_output/` with SHA-256 checksums.
No other molecule was submitted to SwissParam, and nothing in this repository
contacts the server.

SwissParam is a free web service from the Molecular Modelling Group of the
University of Lausanne and the SIB Swiss Institute of Bioinformatics
(<https://www.swissparam.ch>). It returns ligand parameters that are meant to
be combined with the CHARMM family of force fields. Its terms of use state that
it is for research, educational and informational purposes and must not be
used for data that must remain confidential, so do not submit unpublished
compounds you are not free to share.

## Two parameterisation approaches

The submission page offers two approaches (both can be requested at once):

* **MMFF-based.** Bonded terms come from the Merck Molecular Force Field
  (MMFF94); dihedral terms are taken as they are and only the harmonic part of
  bond, angle and improper terms is kept. Partial charges are MMFF94 charges.
  Lennard-Jones parameters are taken from the closest CHARMM36 atom type.
* **MATCH.** Atom types from a pattern-matching typer, with charges and
  parameters assigned from CGenFF by fragment analogy (Yesselman et al. 2012).

The aspirin output in this repository is from the MMFF-based approach: its
atom types are MMFF symbols (`CB`, `CR`, `C=O`, `O=C`, `OR`, `HCMM`, `HOCO`),
and `scripts/06_compare_parameters.py` confirms that its 21 partial charges are
identical to the MMFF94 charges that RDKit assigns to the same molecule
(`results/charges.json`, comparison `mmff94_vs_swissparam`).

## Step 1. Prepare the input

* One molecule per submission, with **all hydrogens**, the intended
  protonation and tautomeric state, correct bond orders, and 3D coordinates.
  SwissParam warns that if hydrogens are missing it may choose a default
  protonation state and rename atoms.
* A Mol2 file is preferred because atom names are kept where possible. The
  inputs in `inputs/*.sdf` can be converted with Open Babel:

  ```bash
  obabel inputs/celecoxib.sdf -O celecoxib.mol2
  ```

* A SMILES string can be submitted instead (this is how the aspirin output
  here was produced); the server then builds the 3D structure and names the
  atoms itself.

## Step 2a. Submit through the web page

1. Open <https://www.swissparam.ch>.
2. Upload the Mol2 file (or draw / paste the molecule in the sketcher).
3. Choose the approach: MMFF-based, MATCH, or both.
4. Launch, wait for the job to finish, and download the results archive.

## Step 2b. Submit from the command line

The server documents a REST interface on port 8443
(<https://www.swissparam.ch/command-line.php>). The commands below follow that
page; they were **not** run for this repository.

```bash
# is the server up?
curl "https://www.swissparam.ch:8443/"

# submit a Mol2 file; approach = both | mmff-based | match
curl -F "myMol2=@celecoxib.mol2" "https://www.swissparam.ch:8443/startparam?approach=mmff-based"

# or submit a SMILES string
curl -g "https://www.swissparam.ch:8443/startparam?mySMILES=CC(=O)Oc1ccccc1C(=O)O&approach=mmff-based"

# the reply contains a session number; poll it, then download the archive
curl "https://www.swissparam.ch:8443/checksession?sessionNumber=<number>"
curl "https://www.swissparam.ch:8443/retrievesession?sessionNumber=<number>" -o results.tar.gz
```

`scripts/swissparam_submit.sh` wraps these four calls for one Mol2 file. It is
included for convenience and is not part of `run_all.sh`.

## Step 3. What comes back

The aspirin archive used here contained these files (all kept in
`params/swissparam/aspirin_neutral/server_output/`):

| File | Content |
|---|---|
| `lig1.itp` | GROMACS topology: `[ atomtypes ]` and `[ pairtypes ]` (CHARMM-style 1-4 Lennard-Jones), then `[ moleculetype ]` with atoms, bonds, pairs, angles, proper dihedrals (function 9) and impropers (function 2), and a `POSRES_LIGAND` block |
| `lig1.pdb` | coordinates with hydrogens, atom names matching the topology |
| `lig1.rtf`, `lig1.par` | the same molecule as a CHARMM residue topology and parameter file |
| `lig1.psf`, `lig1.crd` | CHARMM structure and coordinate files |
| `lig1.mol2` | the 3D structure the server built from the SMILES (Gasteiger charges) |
| `tautomers.smi` | the submitted form and an alternative protonation form (the carboxylate), each with a pH range |

Note that the server parameterised the form that was submitted (neutral
aspirin) even though `tautomers.smi` lists the carboxylate as the form for the
higher pH range. Deciding the protonation state remains the user's job.

## Step 4. Use the output in GROMACS

SwissParam parameters are CHARMM-compatible, so the rest of the system should
use a CHARMM force field (SwissParam's own GROMACS tutorial uses the CHARMM36
port, `charmm36-jul2022.ff`, with CHARMM TIP3P). The `.itp` contains
`[ atomtypes ]` and `[ pairtypes ]`, so it must be included **after** the
force field and **before** any `[ moleculetype ]`:

```
#include "charmm36-jul2022.ff/forcefield.itp"
#include "lig1.itp"                 ; ligand atomtypes, pairtypes and moleculetype
#include "topol_Protein_chain_A.itp"
#include "charmm36-jul2022.ff/tip3p.itp"
#include "charmm36-jul2022.ff/ions.itp"
```

Two SwissParam `.itp` files cannot simply be included one after the other,
because the second one's `[ atomtypes ]` would come after the first
`[ moleculetype ]`; their type sections have to be merged by hand.

For the single-molecule check in this repository the CHARMM `[ defaults ]`
line (`1 2 yes 1.0 1.0`) is written directly, because no CHARMM36 port is
installed here (`scripts/topology_tools.py`, `write_vacuum_top`). For that
reason the SwissParam topology was tested **in vacuum only**, not in water.

## Things to check before using the output

* Total charge equals the intended formal charge (here 0.000).
* Atom order and names match your coordinates; if you submitted SMILES, the
  server's atom order is its own (see `params/swissparam/aspirin_neutral/atom_map.json`
  for how it was mapped onto `inputs/aspirin_neutral.sdf`).
* Equilibrium values that look unusual. In the aspirin output the
  C(aryl)–O–C(=O) ester angle has θ0 = 95.3° (GAFF2: 121.3°), and the minimised
  vacuum geometry shows the consequence; see the README results section.
