"""EXX + RPA total energy of one pilot cell with GPAW, in stages.

Cells: diamond64 (2x2x2 conventional, 64 atoms), vacancy63, split65 (<100>
split interstitial), graphite (AB, experimental geometry) and graphite_d<d>
(AB graphite with interlayer distance d in Angstrom, for the exfoliation energy).

  mpiexec -n 24 gpaw python cell_rpa.py -- --cell vacancy63 --stage relax   # PBE, positions only
  mpiexec -n 24 gpaw python cell_rpa.py -- --cell vacancy63 --stage gs      # PBE SCF -> <cell>_scf.gpw
  mpiexec -n 24 gpaw python cell_rpa.py -- --cell vacancy63 --stage diag    # full diagonalisation -> <cell>.gpw
  mpiexec -n 24 gpaw python cell_rpa.py -- --cell vacancy63 --stage rpa     # EXX + RPA

Full diagonalisation cannot be domain-parallel in GPAW 26; the diag stage
restarts from the SCF file with band parallelisation instead. Output:
results/rpa_pilot/<cell>.json; relaxed geometries in results/rpa_pilot/<cell>_relaxed.xyz.
"""
import argparse
import json
import time
from pathlib import Path

import numpy as np
from ase import Atoms
from ase.build import bulk
from ase.io import read, write
from ase.optimize import BFGS
from gpaw import GPAW, PW, FermiDirac
from gpaw.mpi import world

A_DIAMOND = 3.567
A_GRAPHITE, D_GRAPHITE = 2.464, 3.355


def build(cell):
    if cell.startswith('graphite'):
        d = float(cell.split('_d')[1]) if '_d' in cell else D_GRAPHITE
        atoms = Atoms('C4', cell=[A_GRAPHITE, A_GRAPHITE, 2 * d, 90, 90, 120], pbc=True,
                      scaled_positions=[(0, 0, 0), (1 / 3, 2 / 3, 0),
                                        (0, 0, 0.5), (2 / 3, 1 / 3, 0.5)])
        nk = max(1, round(16 * A_GRAPHITE / (2 * d)))     # same spacing along c as in-plane
        return atoms, (8, 8, nk), False
    atoms = bulk('C', 'diamond', a=A_DIAMOND, cubic=True) * (2, 2, 2)
    if cell == 'diamond64':
        return atoms, (2, 2, 2), False
    if cell == 'vacancy63':
        del atoms[0]
        return atoms, (2, 2, 2), True
    if cell == 'split65':
        p = atoms.positions[0].copy()
        del atoms[0]
        delta = np.array([0.78, 0, 0])                      # <100> dumbbell, ~1.56 A apart
        atoms += Atoms('C2', positions=[p - delta, p + delta])
        return atoms, (2, 2, 2), True
    raise ValueError(cell)


parser = argparse.ArgumentParser()
parser.add_argument('--cell', required=True)
parser.add_argument('--stage', choices=['relax', 'gs', 'diag', 'rpa'], required=True)
parser.add_argument('--pw', type=float, default=600.0)
parser.add_argument('--ecut', type=float, nargs='+', default=[200, 250, 300, 350])
parser.add_argument('--fmax', type=float, default=0.02)
parser.add_argument('--nblocks', type=int, default=1,
                    help='G-vector blocks in the RPA. Wave functions are replicated over '
                         'the blocks, so >1 multiplies memory; 1 for 64-atom cells')
parser.add_argument('--out', default='results/rpa_pilot')
args = parser.parse_args()

out = Path(args.out)
if world.rank == 0:
    out.mkdir(parents=True, exist_ok=True)
world.barrier()
name = args.cell
gpw, gpw_scf, relaxed, stage_json = (out / f'{name}.gpw', out / f'{name}_scf.gpw',
                                     out / f'{name}_relaxed.xyz', out / f'{name}_gs.json')
atoms, kpts, needs_relax = build(name)
if needs_relax and relaxed.exists():
    atoms = read(relaxed)
timings = {}


def pbe_calc(txt, **kw):
    return GPAW(mode=PW(args.pw), xc='PBE', kpts={'size': kpts, 'gamma': True},
                occupations=FermiDirac(0.01), txt=str(out / txt), **kw)


if args.stage == 'relax':
    if not needs_relax:
        raise SystemExit(f'{name}: fixed geometry, nothing to relax')
    t0 = time.time()
    atoms.calc = pbe_calc(f'{name}_relax.txt', symmetry='off')
    opt = BFGS(atoms, logfile=str(out / f'{name}_relax.log'))
    opt.run(fmax=args.fmax, steps=150)
    if world.rank == 0:
        write(relaxed, atoms)
        print(f'relaxed {name} in {opt.get_number_of_steps()} steps, '
              f'{time.time() - t0:.0f} s, E_pbe = {atoms.get_potential_energy():.4f} eV')
    raise SystemExit

if args.stage == 'gs':
    t0 = time.time()
    calc = pbe_calc(f'{name}_pbe.txt', convergence={'density': 1e-6})
    atoms.calc = calc
    e_pbe = atoms.get_potential_energy()
    calc.write(str(gpw_scf), mode='all')
    timings['pbe_scf'] = time.time() - t0
    if world.rank == 0:
        gs = {'E_pbe': e_pbe, 'natoms': len(atoms),
              'timings_s': timings, 'ntasks_gs': world.size}
        if stage_json.exists():               # keep a cached EXX energy (independent of nbands)
            old = json.loads(stage_json.read_text())
            if 'E_hf' in old:
                gs['E_hf'] = old['E_hf']
                gs['timings_s']['exx'] = old['timings_s'].get('exx')
        stage_json.write_text(json.dumps(gs) + '\n')
    raise SystemExit

if args.stage == 'diag':
    gs = json.loads(stage_json.read_text())
    # bands up to ~15 % above the largest response cutoff are enough for RPA
    vol = atoms.get_volume()
    n_g = vol * (max(args.ecut) / 3.81) ** 1.5 / (6 * np.pi**2)
    nbands = int(1.15 * n_g)
    t0 = time.time()
    # full diagonalisation forbids domain parallelisation but takes band
    # parallelisation (ScaLAPACK), which also distributes the H-matrix build
    calc = GPAW(str(gpw_scf), parallel={'domain': 1, 'band': world.size},
                txt=str(out / f'{name}_diag.txt'))
    calc.diagonalize_full_hamiltonian(nbands=nbands)
    calc.write(str(gpw), mode='all')
    gs['timings_s']['full_diag'] = time.time() - t0
    gs['nbands'] = nbands
    if world.rank == 0:
        stage_json.write_text(json.dumps(gs) + '\n')
        gpw_scf.unlink()
    raise SystemExit

gs = json.loads(stage_json.read_text())
timings.update(gs['timings_s'])

if 'E_hf' in gs:                                     # cached from an earlier attempt
    e_hf = gs['E_hf']
else:
    t0 = time.time()
    from gpaw.hybrids.energy import non_self_consistent_energy
    e_hf = float(non_self_consistent_energy(str(gpw), 'EXX').sum())
    timings['exx'] = time.time() - t0
    gs['E_hf'] = e_hf
    gs['timings_s'] = timings
    if world.rank == 0:
        stage_json.write_text(json.dumps(gs) + '\n')

t0 = time.time()
from gpaw.xc.rpa import RPACorrelation
rpa = RPACorrelation(str(gpw), ecut=args.ecut, nblocks=min(args.nblocks, world.size),
                     txt=str(out / f'{name}_rpa.txt'))
e_c = np.asarray(rpa.calculate())
timings['rpa'] = time.time() - t0

x = np.asarray(args.ecut[-3:], float) ** -1.5           # E_c = E_inf + A ecut^-3/2
a, e_inf = np.polyfit(x, e_c[-3:], 1)

n = gs['natoms']
res = {'cell': name, 'natoms': n, 'kpts': list(kpts), 'pw': args.pw, 'ecut': args.ecut,
       'nbands': gs['nbands'],
       'E_pbe': gs['E_pbe'], 'E_hf': float(e_hf), 'E_c_rpa': e_c.tolist(),
       'E_c_rpa_extrap': float(e_inf), 'E_rpa_total': float(e_hf + e_inf),
       'E_pbe_per_atom': gs['E_pbe'] / n, 'E_rpa_total_per_atom': float(e_hf + e_inf) / n,
       'timings_s': timings, 'ntasks_gs': gs['ntasks_gs'], 'ntasks_rpa': world.size,
       'gpaw_version': __import__('gpaw').__version__}
if world.rank == 0:
    (out / f'{name}.json').write_text(json.dumps(res, indent=2) + '\n')
    gpw.unlink()
    stage_json.unlink()
    print(json.dumps(res, indent=2))
