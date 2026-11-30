"""Geometry helpers: Kabsch RMSD, bond and angle lists, multi-frame .gro and
.xyz readers. Coordinates are in angstrom throughout."""
from pathlib import Path

import numpy as np
from rdkit import Chem


def kabsch_rmsd(a, b):
    """RMSD between two (N, 3) arrays after optimal superposition."""
    a = a - a.mean(axis=0)
    b = b - b.mean(axis=0)
    h = a.T @ b
    u, s, vt = np.linalg.svd(h)
    d = np.sign(np.linalg.det(vt.T @ u.T))
    rot = vt.T @ np.diag([1.0, 1.0, d]) @ u.T
    diff = (rot @ a.T).T - b
    return float(np.sqrt((diff ** 2).sum(axis=1).mean()))


def heavy_bonds_and_angles(mol):
    heavy = [a.GetIdx() for a in mol.GetAtoms() if a.GetAtomicNum() > 1]
    hs = set(heavy)
    bonds = [(b.GetBeginAtomIdx(), b.GetEndAtomIdx()) for b in mol.GetBonds()
             if b.GetBeginAtomIdx() in hs and b.GetEndAtomIdx() in hs]
    angles = []
    for j in heavy:
        nb = [n.GetIdx() for n in mol.GetAtomWithIdx(j).GetNeighbors() if n.GetIdx() in hs]
        for x in range(len(nb)):
            for y in range(x + 1, len(nb)):
                angles.append((nb[x], j, nb[y]))
    return heavy, bonds, angles


def bond_lengths(xyz, bonds):
    return np.array([np.linalg.norm(xyz[i] - xyz[j]) for i, j in bonds])


def angle_values(xyz, angles):
    out = []
    for i, j, k in angles:
        u, v = xyz[i] - xyz[j], xyz[k] - xyz[j]
        c = np.dot(u, v) / (np.linalg.norm(u) * np.linalg.norm(v))
        out.append(np.degrees(np.arccos(np.clip(c, -1, 1))))
    return np.array(out)


def read_sdf_xyz(path):
    mol = Chem.MolFromMolFile(str(path), removeHs=False)
    return mol, mol.GetConformer().GetPositions()


def read_xyz(path):
    lines = Path(path).read_text().splitlines()
    n = int(lines[0])
    return np.array([[float(v) for v in ln.split()[1:4]] for ln in lines[2:2 + n]])


def read_gro_frames(path):
    """All frames of a (multi-frame) .gro file as a list of (N, 3) arrays in angstrom."""
    lines = Path(path).read_text().splitlines()
    frames, i = [], 0
    while i < len(lines):
        n = int(lines[i + 1])
        block = lines[i + 2:i + 2 + n]
        frames.append(np.array([[float(l[20:28]), float(l[28:36]), float(l[36:44])] for l in block]) * 10.0)
        i += n + 3
    return frames
