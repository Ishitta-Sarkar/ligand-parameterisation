"""Unit tests for the topology parser and geometry helpers."""
import numpy as np

import topology_tools as tt
from geometry import kabsch_rmsd

TOP = """[ defaults ]
1 2 yes 0.5 0.8333
[ atomtypes ]
 ca ca 12.01 0.0 A 0.33 0.41
 ha ha 1.008 0.0 A 0.26 0.07
[ moleculetype ]
 MOL 3
[ atoms ]
 1 ca 1 MOL C1 1 -0.1 12.01
 2 ha 1 MOL H1 2  0.1 1.008
[ bonds ]
 1 2 1 0.1080 300000.0
[ dihedrals ] ; propers
 1 2 1 2 9 180.0 1.0 2
[ dihedrals ] ; impropers
 1 2 1 2 4 180.0 1.0 2
[ settles ]
[ system ]
 test
[ molecules ]
 MOL 1
"""


def test_parse_small_topology(tmp_path):
    f = tmp_path / "t.top"
    f.write_text(TOP)
    types, block, name = tt.split_topology(f)
    assert name == "MOL" and len(types) == 2
    assert "settles" not in block and "system" not in block
    c = tt.count_terms(f)
    assert c["bonds"] == 1 and c["proper_dihedral_terms"] == 1 and c["improper_terms"] == 1
    a = tt.atoms(f)
    assert [x["charge"] for x in a] == [-0.1, 0.1]
    bonds, _ = tt.harmonic_terms(f)
    assert bonds[(1, 2)] == (0.108, 300000.0)


def test_vacuum_top_roundtrip(tmp_path):
    f = tmp_path / "t.top"
    f.write_text(TOP)
    out = tmp_path / "v.top"
    tt.write_vacuum_top(f, "charmm", out)
    txt = out.read_text()
    assert "1 2 yes 1.0 1.0" in txt and "MOL 1" in txt


def test_kabsch_rotation_invariance():
    rng = np.random.default_rng(0)
    a = rng.normal(size=(12, 3))
    q, _ = np.linalg.qr(rng.normal(size=(3, 3)))
    if np.linalg.det(q) < 0:
        q[:, 0] *= -1
    b = a @ q.T + 3.0
    assert kabsch_rmsd(a, b) < 1e-9
    assert kabsch_rmsd(a, a + rng.normal(scale=0.1, size=a.shape)) > 0.05
