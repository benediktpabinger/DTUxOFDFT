"""RPA convergence test on primitive (2-atom) diamond with GPAW.

Two stages, because GPAW's full diagonalisation of the plane-wave Hamiltonian
(needed to get all unoccupied bands for RPA) does not allow domain
parallelisation:
  mpiexec -n 1  gpaw python diamond_conv.py -- --stage gs  --k 8
  mpiexec -n 24 gpaw python diamond_conv.py -- --stage rpa --k 8
Writes results/rpa_pilot/diamond_k<k>.json with PBE, EXX and RPA correlation
energies per atom, the ecut extrapolation and wall times.
"""
import argparse
import json
import time
from pathlib import Path

import numpy as np
from ase.build import bulk
from gpaw import GPAW, PW, FermiDirac
from gpaw.mpi import world

parser = argparse.ArgumentParser()
parser.add_argument('--stage', choices=['gs', 'rpa'], required=True)
parser.add_argument('--k', type=int, default=8, help='k-point grid k x k x k')
parser.add_argument('--pw', type=float, default=600.0, help='ground-state PW cutoff (eV)')
parser.add_argument('--ecut', type=float, nargs='+', default=[200, 250, 300, 350, 400],
                    help='response cutoffs (eV) for the RPA extrapolation')
parser.add_argument('--out', default='results/rpa_pilot')
parser.add_argument('--tag', default='')
args = parser.parse_args()

out = Path(args.out)
if world.rank == 0:
    out.mkdir(parents=True, exist_ok=True)
world.barrier()
name = f'diamond_k{args.k}{args.tag}'
gpw = out / f'{name}.gpw'
stage_json = out / f'{name}_gs.json'
timings = {}

if args.stage == 'gs':
    atoms = bulk('C', 'diamond', a=3.567)
    t0 = time.time()
    calc = GPAW(mode=PW(args.pw), xc='PBE',
                kpts={'size': (args.k, args.k, args.k), 'gamma': True},
                occupations=FermiDirac(0.01),
                convergence={'density': 1e-6},
                txt=str(out / f'{name}_pbe.txt'))
    atoms.calc = calc
    e_pbe = atoms.get_potential_energy()
    timings['pbe_scf'] = time.time() - t0

    t0 = time.time()
    calc.diagonalize_full_hamiltonian()      # all plane-wave bands, needed by RPA
    calc.write(str(gpw), mode='all')
    timings['full_diag'] = time.time() - t0
    if world.rank == 0:
        stage_json.write_text(json.dumps(
            {'E_pbe': e_pbe, 'natoms': len(atoms), 'timings_s': timings,
             'ntasks_gs': world.size}) + '\n')
    raise SystemExit

gs = json.loads(stage_json.read_text())
timings.update(gs['timings_s'])

t0 = time.time()
from gpaw.hybrids.energy import non_self_consistent_energy
e_hf = non_self_consistent_energy(str(gpw), 'EXX').sum()
timings['exx'] = time.time() - t0

t0 = time.time()
from gpaw.xc.rpa import RPACorrelation
rpa = RPACorrelation(str(gpw), ecut=args.ecut, nblocks=min(8, world.size),
                     txt=str(out / f'{name}_rpa.txt'))
e_c = np.asarray(rpa.calculate())
timings['rpa'] = time.time() - t0

# E_c(ecut) = E_inf + A * ecut^(-3/2), fitted on the last three cutoffs
x = np.asarray(args.ecut[-3:], float) ** -1.5
a, e_inf = np.polyfit(x, e_c[-3:], 1)

n = gs['natoms']
e_pbe = gs['E_pbe']
res = {'k': args.k, 'pw': args.pw, 'ecut': args.ecut, 'natoms': n,
       'E_pbe_per_atom': e_pbe / n,
       'E_hf_per_atom': e_hf / n,
       'E_c_rpa_per_atom': (e_c / n).tolist(),
       'E_c_rpa_extrap_per_atom': e_inf / n,
       'E_rpa_total_per_atom': (e_hf + e_inf) / n,
       'timings_s': timings, 'ntasks_gs': gs['ntasks_gs'], 'ntasks_rpa': world.size,
       'gpaw_version': __import__('gpaw').__version__}
if world.rank == 0:
    (out / f'{name}.json').write_text(json.dumps(res, indent=2) + '\n')
    gpw.unlink()                          # the gpw is large; keep only the JSON
    stage_json.unlink()
    print(json.dumps(res, indent=2))
