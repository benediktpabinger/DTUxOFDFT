"""One VASP single point (or PBE relaxation) of a pilot cell at a candidate level of theory.

  python run_vasp.py --cell vacancy63 --xc r2scan_rvv10
  python run_vasp.py --cell vacancy215 --xc pbe --relax      # 216-atom finite-size cells

Runs in data/vasp/<cell>/<xc>/ (VASP_COMMAND from the module, i.e. srun vasp_std) and
writes results/lot_compare/<cell>_<xc>.json. All functionals share ENCUT=600 eV,
PREC=Accurate, EDIFF=1e-6, Gaussian smearing 0.05 eV, spin-paired, and the k-mesh of
pipeline/cells.py, so differences between functionals are not numerical.
"""
import argparse
import json
import sys
import time
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / 'pipeline'))
from cells import build                                   # noqa: E402
from ase.calculators.vasp import Vasp                     # noqa: E402
from ase.io import write                                  # noqa: E402
import numpy as np                                        # noqa: E402

XC = {                                                   # VASP 6.6 INCAR settings
    'pbe':          dict(xc='PBE'),
    'optb88_vdw':   dict(gga='BO', param1=0.1833333333, param2=0.22, luse_vdw=True, aggac=0.0),
    'pbe_mbd':      dict(xc='PBE', ivdw=202),             # MBD@rsSCS
    'pbe_mbdnl':    dict(xc='PBE', ivdw=263),             # MBD-NL
    'scan_rvv10':   dict(metagga='SCAN', luse_vdw=True, bparam=15.7, cparam=0.0093, lasph=True),
    'r2scan_rvv10': dict(metagga='R2SCAN', luse_vdw=True, bparam=11.95, cparam=0.0093, lasph=True),
    'hse06':        dict(xc='PBE', lhfcalc=True, hfscreen=0.2, algo='All', precfock='Fast'),   # no dispersion
    'hse06_mbd':    dict(xc='PBE', lhfcalc=True, hfscreen=0.2, ivdw=202, algo='All',
                         precfock='Fast'),
}

parser = argparse.ArgumentParser()
parser.add_argument('--cell', required=True)
parser.add_argument('--xc', required=True, choices=sorted(XC))
parser.add_argument('--relax', action='store_true', help='PBE relaxation of positions (IBRION=2)')
parser.add_argument('--dry-run', action='store_true', help='write the input files only')
parser.add_argument('--kmult', type=int, default=1, help='multiply the default k-mesh (convergence checks)')
parser.add_argument('--spin', action='store_true', help='spin-polarised (ISPIN=2, high-spin start)')
parser.add_argument('--gamma-only', action='store_true', help='single k-point (Gamma) instead of the default mesh')
parser.add_argument('--geom', help='read atomic positions from this file instead of the default geometry')
parser.add_argument('--bs', action='store_true',
                    help='broken-symmetry singlet: +1/-1 moments on the defect atoms, total moment 0')
parser.add_argument('--fixocc', action='store_true',
                    help='integer occupations, identical at every k-point (ISMEAR=-2, FERWE/FERDO), triplet')
args = parser.parse_args()

atoms, kpts, _ = build(args.cell)
kpts = tuple(k * args.kmult for k in kpts)
if args.gamma_only:
    kpts = (1, 1, 1)
    import os
    # the Gamma-only executable: real orbitals, about half the time and memory
    os.environ['VASP_COMMAND'] = os.environ.get('VASP_COMMAND', 'srun vasp_std').replace('vasp_std', 'vasp_gam')
if args.geom:
    from ase.io import read as _read
    _g = _read(ROOT / args.geom)
    assert len(_g) == len(atoms), 'geometry file does not match the cell'
    atoms.set_positions(_g.get_positions())
tag = args.xc + (f'_k{args.kmult}' if args.kmult != 1 else '') + ('_spin' if args.spin else '') + ('_g' if args.gamma_only else '') + ('_fixocc' if args.fixocc else '') + ('_bs' if args.bs else '')
# a cell name ending in 's' (vacancy63s) is already the spin-polarised defect; no extra tag
workdir = ROOT / 'data' / 'vasp' / args.cell / tag
out = ROOT / 'results' / 'lot_compare'
out.mkdir(parents=True, exist_ok=True)

workdir.mkdir(parents=True, exist_ok=True)
settings = dict(pp='PBE', encut=600, prec='Accurate', ediff=1e-6, ismear=0, sigma=0.05, ispin=1,
                lreal=False, ncore=4, lwave=False, lcharg=False, nelm=120,
                kpts=kpts, gamma=True, directory=str(workdir))
settings.update(XC[args.xc])
if args.spin or atoms.get_initial_magnetic_moments().any():
    settings.update(ispin=2, magmom=[1.0] * len(atoms))
    args.spin = True
bs_atoms = None
if args.bs:
    # Broken-symmetry (open-shell) singlet, the usual single-determinant stand-in for the
    # multi-determinant singlet: opposite moments on the atoms carrying the unpaired electrons,
    # total moment constrained to zero. Vacancy: the 4 neighbours of the empty site (2 up, 2 down);
    # split interstitial: the two dumbbell atoms (last two atoms).
    from ase.geometry import find_mic
    _, dist = find_mic(atoms.positions, atoms.cell, pbc=True)       # defect site is the origin
    if args.cell.startswith('vacancy'):
        bs_atoms = [int(i) for i in np.argsort(dist)[:4]]
        signs = [1, 1, -1, -1]
    else:
        bs_atoms = [len(atoms) - 2, len(atoms) - 1]
        signs = [1, -1]
    mag = [0.0] * len(atoms)
    for i, sg in zip(bs_atoms, signs):
        mag[i] = 1.0 * sg
    settings.update(ispin=2, magmom=mag, nupdown=0, lorbit=11, isym=0)
    args.spin = True
if args.fixocc:
    # same integer filling at every k-point: N/2+1 spin-up and N/2-1 spin-down bands (S = 1).
    # ISYM=0: the 2x2x2 Gamma-centred mesh then has all 8 points (none are related by time reversal).
    nel = 4 * len(atoms)
    nup, ndn, nk = nel // 2 + 1, nel // 2 - 1, int(np.prod(kpts))
    nb = -(-(nel // 2 + 64) // 24) * 24                    # VASP rounds NBANDS up to a multiple of NPAR; pick one it keeps
    settings.update(ismear=-2, isym=0, nbands=nb, nupdown=2,
                    custom={'FERWE': ' '.join([f'{nup}*1.0 {nb - nup}*0.0'] * nk),
                            'FERDO': ' '.join([f'{ndn}*1.0 {nb - ndn}*0.0'] * nk)})
    settings.pop('sigma', None)
if args.relax:
    # symmetry off and a small random kick, otherwise a defect started from the ideal
    # lattice stays on the symmetric saddle point (Jahn-Teller distortion never happens)
    settings.update(ibrion=2, isif=2, nsw=150, ediffg=-0.02, isym=0)
    contcar = workdir / 'CONTCAR'
    if contcar.exists() and contcar.stat().st_size > 0:   # continue an unfinished relaxation
        from ase.io import read
        atoms.set_positions(read(contcar).get_positions())
        print(f'continuing from {contcar}')
    else:
        atoms.rattle(stdev=0.02, seed=0)
calc = Vasp(**settings)
atoms.calc = calc

if args.dry_run:
    calc.write_input(atoms)
    print(f'inputs written to {workdir}')
    raise SystemExit

t0 = time.time()
energy = atoms.get_potential_energy()
res = {'cell': args.cell, 'xc': args.xc, 'tag': tag, 'natoms': len(atoms), 'kpts': list(kpts),
       'spin': args.spin, 'relaxed': args.relax,
       'energy': float(energy), 'energy_per_atom': float(energy) / len(atoms),
       'incar': {k: v for k, v in settings.items() if k not in ('directory', 'kpts')},
       'wall_s': time.time() - t0, 'ntasks': calc.int_params.get('ncore')}
if args.spin:
    res['magmom'] = float(atoms.get_magnetic_moment())
if bs_atoms is not None:
    m = atoms.get_magnetic_moments()
    res['bs_atoms'] = bs_atoms
    res['bs_local_moments'] = [float(m[i]) for i in bs_atoms]
    res['sum_abs_moments'] = float(abs(m).sum())
if args.relax:
    res['fmax'] = float(abs(atoms.get_forces()).max())
    write(out / f'{args.cell}_{tag}_relaxed.xyz', atoms)
(out / f'{args.cell}_{tag}.json').write_text(json.dumps(res, indent=2) + '\n')
print(json.dumps(res, indent=2))
# keep the file count down. Only this run's directory: deleting vasprun.xml under another tag of the
# same cell kills rank 0 of a VASP run still writing there (the other ranks then spin until the time limit).
for name in ('WAVECAR', 'CHG', 'CHGCAR', 'vasprun.xml'):
    (workdir / name).unlink(missing_ok=True)
