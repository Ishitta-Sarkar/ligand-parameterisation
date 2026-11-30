#!/usr/bin/env bash
# Rebuild everything from ligands.csv: inputs, parameters for both offline
# routes, the SwissParam import, the xTB reference, the GROMACS checks, the
# comparisons, the figures, results/summary.json, and the tests.
#   conda env create -f environment.yml && conda activate ligand-params
#   ./run_all.sh
# Environment variables: LIGPARAM_WORK (scratch directory, default ./work),
#                        NTOMP (threads for the water-box runs, default 8)
set -euo pipefail
cd "$(dirname "$0")"
export LIGPARAM_WORK=${LIGPARAM_WORK:-$PWD/work}
NTOMP=${NTOMP:-8}

python scripts/00_build_inputs.py
python scripts/01_gaff2_am1bcc.py
python scripts/02_openff_sage.py
python scripts/03_swissparam_import.py
python scripts/04_xtb_reference.py
python scripts/05_run_gromacs.py --threads "$NTOMP"
python scripts/06_compare_parameters.py
python scripts/07_analyse_gromacs.py
python scripts/08_am1bcc_conformer_sensitivity.py
python scripts/09_figures.py
python scripts/10_summary.py > /dev/null
python -m pytest -q tests
