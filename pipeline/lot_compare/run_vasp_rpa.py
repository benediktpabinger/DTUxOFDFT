"""EXX + ACFDT-RPA total energy of one pilot cell in VASP 6 (low-scaling ALGO = ACFDTR).

  python run_vasp_rpa.py --cell split65s [--encutgw 200] [--algo ACFDTR|ACFDT] [--dry-run]

Four VASP runs in data/vasp_rpa/<cell>/, each reading the previous WAVECAR:
  1. dft    PBE ground state (ISPIN=2 when the cell carries magnetic moments)
  2. exact  exact diagonalisation of all plane-wave bands (NBANDS = number of plane waves), LOPTICS
  3. exx    Hartree-Fock energy on the PBE orbitals (AEXX=1, no semilocal correlation), from step 1
  4. rpa    RPA correlation energy, VASP extrapolates over response cutoffs up to ENCUTGW
Result: results/lot_compare/<cell>_vasp_rpa.json with E_dft, E_hf, E_c_rpa (extrapolated) and
E_rpa = E_hf + E_c_rpa, the raw cutoff table, and wall times. Same cells, k-meshes, ENCUT and
smearing as the other VASP runs (pipeline/cells.py, run_vasp.py).
"""
import argparse
import json
import os
import re
import shutil
import subprocess
import sys
import time
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / 'pipeline'))
from cells import build                                   # noqa: E402
from ase.calculators.vasp import Vasp                     # noqa: E402

parser = argparse.ArgumentParser()
parser.add_argument('--cell', required=True)
parser.add_argument('--encutgw', type=float, default=200.0, help='max response cutoff (eV)')
parser.add_argument('--nomega', type=int, default=16)
parser.add_argument('--algo', default='ACFDTR', choices=['ACFDTR', 'ACFDT'])
parser.add_argument('--dry-run', action='store_true')
args = parser.parse_args()

atoms, kpts, _ = build(args.cell)
spin = bool(atoms.get_initial_magnetic_moments().any())
workdir = ROOT / 'data' / 'vasp_rpa' / args.cell
workdir.mkdir(parents=True, exist_ok=True)
out = ROOT / 'results' / 'lot_compare'
out.mkdir(parents=True, exist_ok=True)
vasp_cmd = os.environ.get('VASP_COMMAND', 'srun vasp_std')

common = dict(pp='PBE', encut=600, prec='Accurate', ediff=1e-8, ismear=0, sigma=0.05,
              lreal=False, kpts=kpts, gamma=True, directory=str(workdir),
              ispin=2 if spin else 1, lcharg=False)
if spin:
    common['magmom'] = [1.0] * len(atoms)

# step 1 inputs via ASE (POSCAR, POTCAR, KPOINTS, INCAR); later steps rewrite INCAR only
calc = Vasp(xc='PBE', lwave=True, ncore=4, nelm=200, **common)
calc.write_input(atoms)

steps = {
    'exact': dict(ISTART=1, ALGO='Exact', NELM=1, LOPTICS='.TRUE.', LWAVE='.TRUE.', LPEAD='.TRUE.'),
    'exx':   dict(ISTART=1, ALGO='EIGENVAL', NELM=1, LHFCALC='.TRUE.', AEXX=1.0, ALDAC=0.0, AGGAC=0.0,
                  PRECFOCK='Normal', LWAVE='.FALSE.'),
    'rpa':   dict(ISTART=1, ALGO=args.algo, NOMEGA=args.nomega, ENCUTGW=args.encutgw,
                  PRECFOCK='Normal', LWAVE='.FALSE.'),
}


def write_incar(extra):
    base = dict(ENCUT=600, PREC='Accurate', EDIFF='1E-8', ISMEAR=0, SIGMA=0.05, LREAL='.FALSE.',
                ISPIN=2 if spin else 1, LCHARG='.FALSE.', GGA='PE')
    if spin:
        base['MAGMOM'] = f'{len(atoms)}*1.0'
    base.update(extra)
    (workdir / 'INCAR').write_text(''.join(f'{k} = {v}\n' for k, v in base.items()))


def run(step):
    t0 = time.time()
    with open(workdir / f'stdout.{step}', 'w') as fd:
        subprocess.run(vasp_cmd, shell=True, cwd=workdir, stdout=fd, stderr=subprocess.STDOUT, check=True)
    shutil.copy(workdir / 'OUTCAR', workdir / f'OUTCAR.{step}')
    return time.time() - t0


def toten(step):
    txt = (workdir / f'OUTCAR.{step}').read_text()
    return float(re.findall(r'free  energy   TOTEN\s*=\s*([-\d.]+)', txt)[-1])


if args.dry_run:
    write_incar(steps['rpa'])
    print(f'inputs written to {workdir} (INCAR shows the rpa step); spin={spin} kpts={kpts}')
    raise SystemExit

timings = {}
timings['dft'] = run('dft')
e_dft = toten('dft')
npw = int(re.findall(r'maximum number of plane-waves:\s*(\d+)', (workdir / 'OUTCAR.dft').read_text())[-1])
shutil.copy(workdir / 'WAVECAR', workdir / 'WAVECAR.dft')

# the exact diagonalisation needs all plane-wave bands; it also needs NCORE=1 (no band
# parallelisation restriction in ScaLAPACK diagonalisation) -- leave NCORE unset
write_incar(dict(steps['exact'], NBANDS=npw))
timings['exact'] = run('exact')
shutil.copy(workdir / 'WAVECAR', workdir / 'WAVECAR.exact')

shutil.copy(workdir / 'WAVECAR.dft', workdir / 'WAVECAR')
write_incar(steps['exx'])
timings['exx'] = run('exx')
e_hf = toten('exx')

shutil.copy(workdir / 'WAVECAR.exact', workdir / 'WAVECAR')
write_incar(dict(steps['rpa'], NBANDS=npw))
timings['rpa'] = run('rpa')
txt = (workdir / 'OUTCAR.rpa').read_text()
table = [l for l in txt.splitlines() if re.search(r'cutoff energy|converged value|^\s+\d+\.\d+\s+\d+\.\d+\s+-\d', l)]
m = re.findall(r'converged value\s+([-\d.]+)', txt)
e_c = float(m[-1]) if m else None
for f in ['WAVECAR', 'WAVECAR.dft', 'WAVECAR.exact', 'CHG', 'CHGCAR', 'vasprun.xml']:
    (workdir / f).unlink(missing_ok=True)

res = {'cell': args.cell, 'natoms': len(atoms), 'kpts': list(kpts), 'spin': spin, 'npw_nbands': npw,
       'algo': args.algo, 'encutgw': args.encutgw, 'nomega': args.nomega,
       'E_dft': e_dft, 'E_hf': e_hf, 'E_c_rpa': e_c,
       'E_rpa': (e_hf + e_c) if e_c is not None else None,
       'rpa_table': table[-20:], 'timings_s': timings}
(out / f'{args.cell}_vasp_rpa.json').write_text(json.dumps(res, indent=2) + '\n')
print(json.dumps(res, indent=2))
