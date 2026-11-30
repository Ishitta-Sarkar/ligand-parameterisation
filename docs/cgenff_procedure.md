# CGenFF (ParamChem / cgenff.com): how to obtain and use parameters

**Status in this repository: documented procedure only. No CGenFF parameters
were generated or used here.** The CGenFF program is distributed under licence
and its web interface needs a registered account, so this route could not be
run as part of an automated, licence-free workflow. Nothing below is a result.

## What CGenFF is

The CHARMM General Force Field (Vanommeslaeghe et al. 2010) covers drug-like
molecules in a way that is consistent with the CHARMM36 biomolecular force
fields. The CGenFF program assigns atom types with a rule-based typer, takes
bonded parameters by analogy from the closest existing parameters, and builds
charges with an extended bond-charge-increment scheme (Vanommeslaeghe and
MacKerell 2012; Vanommeslaeghe, Raman and MacKerell 2012). Every analogy comes
with a **penalty score**, which is the main thing to read in the output.

## Access

* Web: the CGenFF web app at <https://cgenff.com> is free for academic use
  after registration. The original ParamChem interface is referred to on the
  MacKerell lab pages (<http://mackerell.umaryland.edu/cgenff_prgrm.php>).
* Program: a not-for-profit binary licence can be requested from the MacKerell
  lab; commercial users obtain it from SilcsBio.
* CHARMM-GUI's Ligand Reader & Modeler also produces CGenFF parameters and can
  write GROMACS input.

## Procedure

1. **Prepare a Mol2 file** with all hydrogens, the correct protonation and
   tautomeric state and correct bond orders. The MacKerell lab notes that bond
   orders in the Mol2 must be right for correct typing. From this repository:

   ```bash
   obabel inputs/celecoxib.sdf -O celecoxib.mol2
   ```

2. **Upload** the Mol2 file to the web app and download the returned stream
   file (`.str`). The stream file contains the residue topology (atom types
   and charges) and any parameters that are not already in CGenFF.
3. **Read the penalties.** Each charge and each new parameter carries a
   penalty. The CGenFF documentation says penalties between 10 and 50 call for
   some basic validation and penalties above 50 usually mean the charge or
   parameter needs further optimisation; even low penalties are not a
   guarantee. Record the CGenFF program and force-field versions printed in the
   file header; both are needed to reproduce the result.
4. **Convert for GROMACS.** The MacKerell lab provides a Python conversion
   script for CGenFF stream files that writes a ligand `.itp`, `.prm` and
   coordinates for use with its CHARMM36 GROMACS port (see the GROMACS
   section of the page linked above). The SilcsBio release of the CGenFF
   program also has a GROMACS output option
   (<https://docs.silcsbio.com/2026/cgenff/usage.html>). The protein must then be built with the matching
   CHARMM36 port, and the CGenFF version in the stream file must match the one
   inside that port.
5. **Validate** in the same way as the routes run in this repository: check the
   total charge, minimise the isolated molecule, compare the geometry with a
   quantum-chemical or crystallographic reference, and run a short simulation
   in water (`scripts/05_run_gromacs.py` and `scripts/07_analyse_gromacs.py`
   show one way to do this for any GROMACS topology).

## How it would compare with the routes run here

CGenFF and SwissParam (MATCH approach) both target CHARMM36; GAFF2 and Sage
target the AMBER family and the OpenFF ecosystem respectively. A ligand
parameter set should be used with the protein force field it was built for,
so the choice of route usually follows the protein force field rather than the
other way round.
