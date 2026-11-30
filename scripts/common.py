"""Shared paths and helpers."""
import csv
import json
import os
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
INPUTS = ROOT / "inputs"
PARAMS = ROOT / "params"
RESULTS = ROOT / "results"
FIGURES = ROOT / "figures"
MDP = ROOT / "mdp"
# scratch space; set LIGPARAM_WORK to keep it outside the repository
WORK = Path(os.environ.get("LIGPARAM_WORK", ROOT / "work"))


def ligands():
    with open(ROOT / "ligands.csv", newline="") as fh:
        rows = list(csv.DictReader(fh))
    for r in rows:
        r["formal_charge"] = int(r["formal_charge"])
    return rows


def write_json(path, obj):
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(json.dumps(obj, indent=2, sort_keys=False) + "\n")


def read_json(path):
    return json.loads(Path(path).read_text())
