"""Pilot structures shared by the GPAW (RPA) and VASP (candidate functional) runs.

build(name) -> (atoms, kpts, needs_relax). PBE-relaxed defect geometries are
read from results/rpa_pilot/<name>_relaxed.xyz when present, so every level of
theory is evaluated on identical atoms.
"""
import os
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


CGAP_FILE = Path(__file__).resolve().parents[1] / 'data' / 'cgap20u' / 'train_GAP20_optB88vdW.xyz.gz'


def build(name, relaxed_dir=RELAXED_DIR):
    """Names: cgap<i>, graphite[_d<d>][_k<n>], diamond2[_k<n>], diamond64/216, vacancy63/215, split65/217.
    A trailing 's' on a defect cell (vacancy63s, split65s) means the spin-polarised (triplet)
    defect: geometry from the VASP ISPIN=2 relaxation and initial magnetic moments set, which
    the GPAW/VASP runners read as the signal to run spin-polarised."""
    if name.startswith('cgap'):
        # cgap<i>: structure number i (0-based) of the C-GAP-20U training file, exactly as published
        # (no relaxation). The published energy and forces go along as ref_energy / ref_forces.
        # cgap<i>_k<n>: n x n x n Gamma-centred mesh (for the GPAW RPA runs; VASP takes --kdensity);
        # a further _<tag> only names the outputs (cgap1750_k2_e450: response cutoffs up to 450 eV)
        kn = 1
        if '_k' in name:
            name, kn = name.split('_k')[0], int(name.split('_k')[1].split('_')[0])
        frame = CGAP_FILE.parent / 'frames' / f'{name}.xyz'
        if not frame.exists():                        # cut the one frame out of the archive (reading by index is slow)
            import gzip
            frame.parent.mkdir(exist_ok=True)
            with gzip.open(CGAP_FILE, 'rt') as f:
                for _ in range(int(name[4:])):
                    for _ in range(int(f.readline()) + 1):
                        f.readline()
                n = f.readline()
                # write-then-rename: jobs started together on one cell otherwise read a half-written file
                tmp = frame.with_suffix(f'.{os.getpid()}.tmp')
                tmp.write_text(n + ''.join(f.readline() for _ in range(int(n) + 1)))
                tmp.replace(frame)
        atoms = read(frame)
        atoms.info['ref_energy'] = float(atoms.get_potential_energy())
        atoms.arrays['ref_forces'] = atoms.get_forces()
        atoms.calc = None
        atoms.pbc = True                              # the file says pbc="F F F" for every structure
        return atoms, (kn, kn, kn), False             # VASP: mesh comes from run_vasp.py --kdensity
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
    elif n == 3:
        atoms = _embed_small_relaxation(atoms, base, relaxed_dir)
    if spin:
        atoms.set_initial_magnetic_moments([1.0] * len(atoms))
    return atoms, (2 * kmult,) * 3, relax


def _embed_small_relaxation(big, base, relaxed_dir):
    """Start a 3x3x3 defect cell from the relaxed 2x2x2 one: every atom of the big cell whose
    minimum-image vector to the defect site (the origin) matches an atom of the small cell gets
    that atom's relaxation displacement; the dumbbell atoms are copied outright. Saves most of
    the (very slow) 216-atom ionic steps and keeps the same local defect structure."""
    from ase.geometry import find_mic
    kind = 'vacancy' if base.startswith('vacancy') else 'split'
    small_name = {'vacancy': 'vacancy63', 'split': 'split65'}[kind]
    spin = '_spin' in str(relaxed_dir) or False
    candidates = [SPIN_RELAXED_DIR / f'{small_name}_pbe_spin_relaxed.xyz',
                  Path(relaxed_dir) / f'{small_name}_relaxed.xyz']
    small_file = next((f for f in candidates if f.exists()), None)
    if small_file is None:
        return big
    small_rel = read(small_file)
    small_ideal = _diamond_supercell(2)
    small_ideal = _vacancy(small_ideal) if kind == 'vacancy' else _split_interstitial(small_ideal)
    n_lat_small = 63 if kind == 'vacancy' else 63          # lattice atoms before the dumbbell
    v_small, _ = find_mic(small_ideal.positions[:n_lat_small], small_ideal.cell, pbc=True)
    disp = small_rel.positions[:n_lat_small] - small_ideal.positions[:n_lat_small]
    disp -= np.round(disp @ np.linalg.inv(small_ideal.cell)) @ small_ideal.cell   # unwrap
    n_lat_big = len(big) - (2 if kind == 'split' else 0)
    v_big, _ = find_mic(big.positions[:n_lat_big], big.cell, pbc=True)
    pos = big.positions.copy()
    matched = 0
    for i in range(n_lat_big):
        d = np.linalg.norm(v_small - v_big[i], axis=1)
        j = int(np.argmin(d))
        if d[j] < 1e-3:
            pos[i] += disp[j]
            matched += 1
    if kind == 'split':                                   # dumbbell: minimum-image vectors from the defect site
        v_db, _ = find_mic(small_rel.positions[n_lat_small:], small_ideal.cell, pbc=True)
        pos[n_lat_big:] = v_db
    big = big.copy()
    big.set_positions(pos)
    big.info['embedded_from'] = f'{small_file.name} ({matched} lattice atoms displaced)'
    return big
