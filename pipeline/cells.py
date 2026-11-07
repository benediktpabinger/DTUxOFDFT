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


SPIN_RELAXED_DIR = RELAXED_DIR.parent / 'lot_compare'     # VASP spin-polarised PBE relaxations


def build(name, relaxed_dir=RELAXED_DIR):
    """Names: graphite[_d<d>][_k<n>], diamond2[_k<n>], diamond64/216, vacancy63/215, split65/217.
    A trailing 's' on a defect cell (vacancy63s, split65s) means the spin-polarised (triplet)
    defect: geometry from the VASP ISPIN=2 relaxation and initial magnetic moments set, which
    the GPAW/VASP runners read as the signal to run spin-polarised."""
    kabs = None                                       # '_k<n>': n k-points per direction (in-plane for graphite)
    if '_k' in name:
        name, k = name.split('_k')
        kabs = int(k)
    if name.startswith('graphite'):
        d = float(name.split('_d')[1]) if '_d' in name else D_GRAPHITE
        atoms = Atoms('C4', cell=[A_GRAPHITE, A_GRAPHITE, 2 * d, 90, 90, 120], pbc=True,
                      scaled_positions=[(0, 0, 0), (1 / 3, 2 / 3, 0),
                                        (0, 0, 0.5), (2 / 3, 1 / 3, 0.5)])
        kin = kabs or 8
        nk = max(1, round(2 * kin * A_GRAPHITE / (2 * d)))      # same spacing along c as in-plane
        return atoms, (kin, kin, nk), False
    if name == 'diamond2':
        return bulk('C', 'diamond', a=A_DIAMOND), (kabs or 10,) * 3, False
    kmult = (kabs or 2) // 2
    spin = name.endswith('s')
    base = name[:-1] if spin else name
    # diamond64 / vacancy63 / split65 (2x2x2) and diamond216 / vacancy215 / split217 (3x3x3)
    n = 2 if base.endswith(('64', '63', '65')) else 3
    atoms = _diamond_supercell(n)
    if base.startswith('diamond'):
        return atoms, (2 * kmult,) * 3, False
    if base.startswith('vacancy'):
        atoms, relax = _vacancy(atoms), True
    elif base.startswith('split'):
        atoms, relax = _split_interstitial(atoms), True
    else:
        raise ValueError(name)
    relaxed = (SPIN_RELAXED_DIR / f'{base}_pbe_spin_relaxed.xyz' if spin
               else Path(relaxed_dir) / f'{base}_relaxed.xyz')
    if relaxed.exists():
        atoms = read(relaxed)
    elif spin:
        raise FileNotFoundError(f'{relaxed}: run the VASP spin-polarised relaxation first')
    if spin:
        atoms.set_initial_magnetic_moments([1.0] * len(atoms))
    return atoms, (2 * kmult,) * 3, relax
