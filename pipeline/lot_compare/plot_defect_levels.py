"""Kohn-Sham defect levels of the diamond vacancy and <100> split interstitial, placed in the
bulk band gap (PBE, VASP, 64-atom cells).

Alignment: eigenvalues of each defect cell are shifted by the change of the electrostatic
potential at the core of the atom farthest from the defect (OUTCAR 'average (electrostatic)
potential at core'), relative to the bulk 64-atom cell. Valence-band maximum from the bulk
64-atom cell (Gamma); band gap from the 2-atom cell at 10x10x10 k, which samples the conduction
band minimum near 0.8 Gamma-X that the 2x2x2 supercell mesh misses.
Usage: python plot_defect_levels.py out.png
"""
import re
import sys
from pathlib import Path

import numpy as np
import matplotlib; matplotlib.use('Agg')
import matplotlib.pyplot as plt
from ase.io import read

V = Path(__file__).resolve().parents[2] / 'data' / 'vasp'


def eig(path):
    L = (path / 'EIGENVAL').read_text().split('\n')
    nel, nk, nb = map(int, L[5].split()[:3])
    i, out = 7, []
    for _ in range(nk):
        w = float(L[i].split()[3]); i += 1
        out.append((w, [L[i + j].split() for j in range(nb)])); i += nb + 1
    return nel, out


def core_pot(path):
    txt = (path / 'OUTCAR').read_text()
    blk = txt.split('average (electrostatic) potential at core')[-1].split('\n\n')[0]
    blk = blk.split('(the norm of the test charge is')[1].split('\n', 1)[1]
    vals = re.findall(r'\s(\d+)\s+(-?\d+\.\d+)', blk)
    return np.array([float(v) for _, v in sorted(vals, key=lambda t: int(t[0]))])


def far_atom(path):
    a = read(path / 'CONTCAR' if (path / 'CONTCAR').stat().st_size else path / 'POSCAR')
    d = a.get_distances(range(len(a)), [0, 0, 0] if False else 0, mic=True) if False else None
    from ase.geometry import find_mic
    v, dist = find_mic(a.positions, a.cell, pbc=True)   # distance from the defect site at the origin
    return int(np.argmax(dist)), dist.max()


# bulk reference
bulk = V / 'diamond64' / 'pbe'
_, bk = eig(bulk)
vbm = max(float(r[1]) for _, rows in bk for r in rows if float(r[2]) > 0.5)
vbulk = core_pot(bulk).mean()
_, b2 = eig(V / 'diamond2' / 'pbe')
vbm2 = max(float(r[1]) for _, rows in b2 for r in rows if float(r[2]) > 0.5)
cbm2 = min(float(r[1]) for _, rows in b2 for r in rows if float(r[2]) < 0.5)
gap = cbm2 - vbm2

cases = [('vacancy63/pbe', 'Vacancy\nspin-paired', None), ('vacancy63/pbe_spin', 'Vacancy\ntriplet', 'both'),
         ('split65/pbe', 'Split interstitial\nspin-paired', None), ('split65/pbe_spin', 'Split interstitial\ntriplet', 'both')]

fig, ax = plt.subplots(figsize=(10, 7))
ax.axhspan(-1.6, 0, color='#1f5fa8', alpha=0.13, lw=0)
ax.axhspan(gap, gap + 1.2, color='#a8501f', alpha=0.13, lw=0)
ax.axhline(0, color='#1f5fa8', lw=1.2); ax.axhline(gap, color='#a8501f', lw=1.2)
ax.text(-0.45, -0.25, 'valence band (bulk VBM = 0)', color='#1f5fa8', fontsize=9, va='top')
ax.text(-0.45, gap + 0.08, f'conduction band (bulk CBM, PBE gap {gap:.2f} eV)', color='#a8501f', fontsize=9)

xpos, labels, info = 0, [], []
for path, label, spinmode in cases:
    p = V / path
    nel, ks = eig(p)
    spin = len(ks[0][1][0]) == 5
    ia, dmax = far_atom(p)
    dV = core_pot(p)[ia] - vbulk
    txt = (p / 'OUTCAR').read_text()
    ef = float(re.findall(r'E-fermi :\s+([-\d.]+)', txt)[-1]) - dV - vbm
    chans = [0, 1] if spin else [0]
    for s in chans:
        x = xpos + (s * 0.5 if spin else 0.25)
        nb = len(ks[0][1])
        for b in range(nb):
            e = np.array([float(rows[b][1 + s]) for _, rows in ks]) - dV - vbm
            w = np.array([w for w, _ in ks])
            occ = np.array([float(rows[b][(3 + s) if spin else 2]) for _, rows in ks])
            em = (e * w).sum() / w.sum(); om = (occ * w).sum() / w.sum()
            if not (-0.5 < em < gap - 0.05): continue
            col = '#1f5fa8' if om > 0.98 else ('#c9c7bf' if om < 0.02 else '#e0a020')
            ax.fill_between([x + 0.06, x + 0.44], e.min(), e.max(), color=col, alpha=0.25, lw=0)
            ax.plot([x + 0.06, x + 0.44], [em, em], color=col, lw=2.6, solid_capstyle='butt')
        if spin:
            ax.text(x + 0.25, -0.75, '↑' if s == 0 else '↓', ha='center', fontsize=13, color='#444')
    ax.plot([xpos + 0.02, xpos + 0.98], [ef, ef], color='#666', lw=1, ls=':')
    labels.append((xpos + 0.5, label))
    info.append(f'{label.replace(chr(10), " ")}: ΔV = {dV:+.3f} eV (atom {ia+1}, {dmax:.1f} Å from defect)')
    xpos += 1.4

ax.set_xticks([x for x, _ in labels]); ax.set_xticklabels([l for _, l in labels], fontsize=10)
ax.set_xlim(-0.5, xpos - 0.3); ax.set_ylim(-1.0, gap + 0.6)
ax.set_ylabel('Energy relative to bulk VBM (eV)')
for sp in ['top', 'right']: ax.spines[sp].set_visible(False)
ax.set_title('Kohn–Sham defect levels in the diamond band gap (PBE, 64-atom cells)', fontsize=12)
fig.text(0.01, 0.01, 'Line = k-weighted mean level; shaded = spread over the 2×2×2 k-points. Blue occupied, grey empty, amber partly filled. '
         'Dotted = Fermi level of the defect cell.\nAlignment via core potential of the atom farthest from the defect:\n' + '\n'.join(info), fontsize=7.5, color='#444', va='bottom')
fig.tight_layout(rect=(0, 0.15, 1, 1))
fig.savefig(sys.argv[1], dpi=150)
print(f'bulk VBM {vbm:.3f} eV (64-atom, Gamma), gap {gap:.3f} eV (2-atom, 10^3 k)'); print('\n'.join(info))
