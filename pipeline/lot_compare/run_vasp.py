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
import os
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
    'pbe_mbdnl':    dict(xc='PBE', ivdw=263),             # MBD@rsSCS/FI (fractionally ionic), NOT MBD-NL: the key
                                                          # is a misnomer kept for the result file names; VASP has no MBD-NL
    'scan_rvv10':   dict(metagga='SCAN', luse_vdw=True, bparam=15.7, cparam=0.0093, lasph=True),
    'r2scan_rvv10': dict(metagga='R2SCAN', luse_vdw=True, bparam=11.95, cparam=0.0093, lasph=True),
    'hse06':        dict(xc='PBE', lhfcalc=True, hfscreen=0.2, algo='All', precfock='Fast'),   # no dispersion
    'pbe_d3':       dict(xc='PBE', ivdw=12),              # D3(BJ), VASP's PBE parameters
    'hse06_d3':     dict(xc='PBE', lhfcalc=True, hfscreen=0.2, algo='All', precfock='Fast', ivdw=12,
                         vdw_s8=2.310, vdw_a1=0.383, vdw_a2=5.685),   # D3(BJ) with Grimme's HSE06 parameters
    'hse06_mbd':    dict(xc='PBE', lhfcalc=True, hfscreen=0.2, ivdw=202, algo='All',
                         precfock='Fast'),
    # MBD@rsSCS through libMBD (needs a VASP built with -DLIBMBD): analytical forces and its own k-mesh
    'pbe_libmbd':   dict(xc='PBE', ivdw=14),
    'hse06_libmbd': dict(xc='PBE', lhfcalc=True, hfscreen=0.2, ivdw=14, algo='All', precfock='Fast'),
}

parser = argparse.ArgumentParser()
parser.add_argument('--cell', required=True)
parser.add_argument('--xc', required=True, choices=sorted(XC))
parser.add_argument('--relax', action='store_true', help='PBE relaxation of positions (IBRION=2)')
parser.add_argument('--dry-run', action='store_true', help='write the input files only')
parser.add_argument('--kmult', type=int, default=1, help='multiply the default k-mesh (convergence checks)')
parser.add_argument('--spin', action='store_true', help='spin-polarised (ISPIN=2, high-spin start)')
parser.add_argument('--gamma-only', action='store_true', help='single k-point (Gamma) instead of the default mesh')
parser.add_argument('--kdensity', type=float,
                    help='k-mesh from a density (points per 1/A, ASE convention: N_i = ceil(density * |b_i|)); '
                         '1 point along vacuum directions. 5.0 is the C-GAP-20U rule (spacing 0.2 1/A)')
parser.add_argument('--nkred', type=int, help='exact exchange on a mesh coarser by this factor (NKREDX/Y/Z)')
parser.add_argument('--sigma', type=float, default=0.05, help='Gaussian smearing width in eV (C-GAP-20U: 0.1)')
parser.add_argument('--collect', action='store_true',
                    help='do not run VASP: write the result file from a finished run in the work directory')
parser.add_argument('--save-wave', action='store_true', help='keep the orbitals (WAVECAR, large)')
parser.add_argument('--geom', help='read atomic positions from this file instead of the default geometry')
parser.add_argument('--bs', action='store_true',
                    help='broken-symmetry singlet: +1/-1 moments on the defect atoms, total moment 0')
parser.add_argument('--prepbe', action='store_true',
                    help='hybrids: converge PBE orbitals on the same mesh first and start the hybrid from them')
parser.add_argument('--fixocc', action='store_true',
                    help='integer occupations, identical at every k-point (ISMEAR=-2, FERWE/FERDO), triplet')
parser.add_argument('--mbd-kdensity', type=float,
                    help='libMBD: its own k-mesh from this density (LIBMBD_K_GRID). Without it VASP 6.6.1 gives libMBD '
                         'half the electronic mesh (6x6x6 -> 3x3x3, 2x2x2 -> 1x1x1), so always set it')
parser.add_argument('--mbd-shift', type=float,
                    help='libMBD: k-mesh shift (LIBMBD_K_GRID_SHIFT; libMBD default 0.5, 0 is Gamma-centred like VASP)')
parser.add_argument('--incar', help='settings tests: extra INCAR tags as key=value,key=value (encut=800,addgrid=True); '
                                    'needs --suffix so the result gets its own name')
parser.add_argument('--suffix', help='extra tag, e.g. the VASP build when comparing builds')
args = parser.parse_args()

atoms, kpts, _ = build(args.cell)
vacuum = (False,) * 3
if args.kdensity:
    # one density for every cell shape: N_i = ceil(density * |b_i|). A direction counts as vacuum if the
    # atoms leave an empty slab thicker than 4.5 A along it; one k-point there.
    b = np.linalg.norm(2 * np.pi * atoms.cell.reciprocal(), axis=1)
    frac = atoms.get_scaled_positions(wrap=True)
    gaps = [np.diff(np.append(np.sort(frac[:, i]), np.sort(frac[:, i])[0] + 1)).max() * 2 * np.pi / b[i] for i in range(3)]
    vacuum = tuple(bool(g > 4.5) for g in gaps)
    kpts = tuple(1 if v else max(1, int(np.ceil(bi * args.kdensity - 0.01))) for bi, v in zip(b, vacuum))
    if args.mbd_kdensity:
        mbd_kpts = tuple(1 if v else max(1, int(np.ceil(bi * args.mbd_kdensity - 0.01))) for bi, v in zip(b, vacuum))
kpts = tuple(k if v else k * args.kmult for k, v in zip(kpts, vacuum))
if args.gamma_only:
    kpts = (1, 1, 1)
if kpts == (1, 1, 1):
    import os
    # the Gamma-only executable: real orbitals, about half the time and memory
    os.environ['VASP_COMMAND'] = os.environ.get('VASP_COMMAND', 'srun vasp_std').replace('vasp_std', 'vasp_gam')
if args.geom:
    from ase.io import read as _read
    _g = _read(ROOT / args.geom)
    assert len(_g) == len(atoms), 'geometry file does not match the cell'
    atoms.set_positions(_g.get_positions())
tag = args.xc + (f'_d{args.kdensity:g}' if args.kdensity else '') + (f'_k{args.kmult}' if args.kmult != 1 else '') + (f'_nk{args.nkred}' if args.nkred else '') + (f'_s{args.sigma:g}' if args.sigma != 0.05 else '') + ('_spin' if args.spin else '') + ('_g' if args.gamma_only else '') + ('_fixocc' if args.fixocc else '') + ('_bs' if args.bs else '') + (f'_mk{args.mbd_kdensity:g}' if args.mbd_kdensity else '') + (f'_ms{args.mbd_shift:g}' if args.mbd_shift is not None else '') + (f'_{args.suffix}' if args.suffix else '')
# a cell name ending in 's' (vacancy63s) is already the spin-polarised defect; no extra tag
workdir = ROOT / 'data' / 'vasp' / args.cell / tag
out = ROOT / 'results' / 'lot_compare'
out.mkdir(parents=True, exist_ok=True)

workdir.mkdir(parents=True, exist_ok=True)
settings = dict(pp='PBE', encut=600, prec='Accurate', ediff=1e-6, ismear=0, sigma=args.sigma, ispin=1,
                lreal=False, ncore=4, lwave=False, lcharg=False, nelm=120,
                kpts=kpts, gamma=True, directory=str(workdir))
settings.update(XC[args.xc])
if args.mbd_kdensity or args.mbd_shift is not None:
    assert settings.get('ivdw') == 14, '--mbd-kdensity/--mbd-shift need a libMBD functional'
    assert args.mbd_kdensity is None or args.kdensity, '--mbd-kdensity goes with --kdensity'
    settings['custom'] = {**({'LIBMBD_K_GRID': ' '.join(map(str, mbd_kpts))} if args.mbd_kdensity else {}),
                          **({'LIBMBD_K_GRID_SHIFT': args.mbd_shift} if args.mbd_shift is not None else {})}
if args.spin or atoms.get_initial_magnetic_moments().any():
    settings.update(ispin=2, magmom=[1.0] * len(atoms))
    args.spin = True
keep = args.cell.startswith('cgap')
if keep:
    # dataset structures: keep what an orbital-free model could be trained on. CHGCAR (valence density),
    # AECCAR0/1/2 (all-electron density), LOCPOT (total local potential), TAUCAR (meta-GGA only), vasprun.xml.
    settings.update(lcharg=True, laechg=True, lvtot=True, lwave=args.save_wave)
if args.nkred:
    # fine mesh for the orbitals, exchange on every nkred-th point (not along directions with one k-point)
    settings.update({f'nkred{x}': args.nkred if k > 1 else 1 for x, k in zip('xyz', kpts)})
    assert all(k % args.nkred == 0 or k == 1 for k in kpts), f'mesh {kpts} not divisible by NKRED'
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
if args.incar:
    assert args.suffix, '--incar needs --suffix'
    import ast
    for kv in args.incar.split(','):
        k, v = kv.split('=')
        try:
            settings[k.strip().lower()] = ast.literal_eval(v.strip())
        except (ValueError, SyntaxError):
            settings[k.strip().lower()] = v.strip()            # plain words such as algo=All
calc = Vasp(**settings)
atoms.calc = calc

if args.dry_run:
    calc.write_input(atoms)
    print(f'inputs written to {workdir}')
    raise SystemExit

t0 = time.time()
if args.collect:
    calc = Vasp(restart=True, directory=str(workdir))     # reads OUTCAR and vasprun.xml, never starts VASP
    energy = calc.results['energy']
    import re
    t0 -= float(re.search(r'Elapsed time \(sec\):\s+([\d.]+)', (workdir / 'OUTCAR').read_text()).group(1))
else:
    t_pre = None
    if args.prepbe and settings.get('lhfcalc'):
        # metallic and amorphous cells took 40-80 hybrid SCF steps from random orbitals on the doubled mesh;
        # a converged PBE start removes the cheap-to-fix part of that
        hyb = ('lhfcalc', 'hfscreen', 'algo', 'precfock', 'ivdw', 'custom', 'nkredx', 'nkredy', 'nkredz')
        pre = {k: v for k, v in settings.items() if k not in hyb}
        pre.update(lwave=True, lcharg=False, laechg=False, lvtot=False, ediff=1e-5)
        Vasp(**pre).get_potential_energy(atoms.copy())
        t_pre = time.time() - t0
        settings['istart'] = 1
        calc = Vasp(**settings)
        atoms.calc = calc
    energy = atoms.get_potential_energy()
res = {'cell': args.cell, 'xc': args.xc, 'tag': tag, 'natoms': len(atoms), 'kpts': list(kpts),
       'spin': args.spin, 'relaxed': args.relax,
       'energy': float(energy), 'energy_per_atom': float(energy) / len(atoms),
       'incar': {k: v for k, v in settings.items() if k not in ('directory', 'kpts')},
       'wall_s': time.time() - t0, 'ntasks': calc.int_params.get('ncore')}
# all three energies VASP prints: the forces are the derivative of the free energy, 'energy' is ASE's default
# (extrapolated to zero smearing); which one becomes the training label is decided later
import re as _re
_o = (workdir / 'OUTCAR').read_text() if (workdir / 'OUTCAR').exists() else ''
_f = _re.findall(r'free  energy   TOTEN\s*=\s*(-?[\d.]+) eV', _o)
_e = _re.findall(r'energy  without entropy\s*=\s*(-?[\d.]+)\s+energy\(sigma->0\)\s*=\s*(-?[\d.]+)', _o)
if _f and _e:
    res.update(free_energy=float(_f[-1]), energy_without_entropy=float(_e[-1][0]), energy_sigma0=float(_e[-1][1]))
if os.environ.get('VASP_MODULE'):
    res['vasp_module'] = os.environ['VASP_MODULE']
if not args.collect and t_pre is not None:
    res['prepbe_wall_s'] = t_pre
if 'ref_energy' in atoms.info:
    # dataset structure: keep forces and the published labels, and say how metallic the cell is
    f = calc.results['forces'] if args.collect else atoms.get_forces()
    res.update(forces=f.tolist(), ref_energy=atoms.info['ref_energy'], ref_forces=atoms.arrays['ref_forces'].tolist(),
               config_type=atoms.info.get('config_type'), vacuum=list(vacuum), volume=float(atoms.get_volume()))
    try:
        nk = len(calc.get_ibz_k_points())
        spins = (0, 1) if args.spin else (0,)
        eig = np.array([[calc.get_eigenvalues(k, sp) for k in range(nk)] for sp in spins])
        occ = np.array([[calc.get_occupation_numbers(k, sp) for k in range(nk)] for sp in spins]) / (1 if args.spin else 2)   # per state
        res.update(n_ibz_kpts=nk, n_fractional=int(((occ > 0.01) & (occ < 0.99)).sum()),
                   gap=float(eig[occ < 0.5].min() - eig[occ >= 0.5].max()),
                   n_scf=sum(1 for l in open(workdir / 'OSZICAR') if l[:4] in ('DAV:', 'RMM:', 'CGA:', 'SDA:')))
    except Exception as e:                                # diagnostics only
        res['diagnostics_error'] = repr(e)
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
for name in (('CHG',) if args.save_wave else ('CHG', 'WAVECAR')) if keep else ('WAVECAR', 'CHG', 'CHGCAR', 'vasprun.xml'):
    (workdir / name).unlink(missing_ok=True)
if keep:
    import subprocess
    big = [str(workdir / n) for n in ('CHGCAR', 'AECCAR0', 'AECCAR1', 'AECCAR2', 'LOCPOT', 'TAUCAR', 'vasprun.xml') if (workdir / n).exists()]
    subprocess.run(['gzip', '-f', *big], check=False)
