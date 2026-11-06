"""Pilot structures shared by the GPAW (RPA) and VASP (candidate functional) runs.

build(name) -> (atoms, kpts, needs_relax). PBE-relaxed defect geometries are
read from results/rpa_pilot/<name>_relaxed.xyz when present, so every level of
theory is evaluated on identical atoms.
"""
from pathlib import Path

import numpy as np
from ase import Atoms
from ase.build import bulk
from ase.io import read

A_DIAMOND = 3.567
A_GRAPHITE, D_GRAPHITE = 2.464, 3.355
RELAXED_DIR = Path(__file__).resolve().parent.parent / 'results' / 'rpa_pilot'


def _diamond_supercell(n):
    return bulk('C', 'diamond', a=A_DIAMOND, cubic=True) * (n, n, n)


def _vacancy(atoms):
    del atoms[0]
    return atoms


def _split_interstitial(atoms):
    p = atoms.positions[0].copy()
    del atoms[0]
    delta = np.array([0.78, 0, 0])                      # <100> dumbbell, ~1.56 A apart
    atoms += Atoms('C2', positions=[p - delta, p + delta])
    return atoms


def build(name, relaxed_dir=RELAXED_DIR):
    if name.startswith('graphite'):
        d = float(name.split('_d')[1]) if '_d' in name else D_GRAPHITE
        atoms = Atoms('C4', cell=[A_GRAPHITE, A_GRAPHITE, 2 * d, 90, 90, 120], pbc=True,
                      scaled_positions=[(0, 0, 0), (1 / 3, 2 / 3, 0),
                                        (0, 0, 0.5), (2 / 3, 1 / 3, 0.5)])
        nk = max(1, round(16 * A_GRAPHITE / (2 * d)))     # same spacing along c as in-plane
        return atoms, (8, 8, nk), False
    if name == 'diamond2':
        return bulk('C', 'diamond', a=A_DIAMOND), (10, 10, 10), False
    # diamond64 / vacancy63 / split65 (2x2x2) and diamond216 / vacancy215 / split217 (3x3x3)
    n = 2 if name.endswith(('64', '63', '65')) else 3
    atoms = _diamond_supercell(n)
    if name.startswith('diamond'):
        return atoms, (2, 2, 2), False
    if name.startswith('vacancy'):
        atoms, relax = _vacancy(atoms), True
    elif name.startswith('split'):
        atoms, relax = _split_interstitial(atoms), True
    else:
        raise ValueError(name)
    relaxed = Path(relaxed_dir) / f'{name}_relaxed.xyz'
    if relaxed.exists():
        atoms = read(relaxed)
    return atoms, (2, 2, 2), relax
