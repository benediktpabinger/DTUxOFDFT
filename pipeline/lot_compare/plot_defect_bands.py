import re, sys
import matplotlib; matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.colors import LinearSegmentedColormap

def read(path):
    L = open(path + '/EIGENVAL').read().split('\n')
    nel, nk, nb = map(int, L[5].split()[:3])
    i, ks = 7, []
    for _ in range(nk):
        kv = tuple(float(x) for x in L[i].split()[:3]); i += 1
        ks.append((kv, [L[i + j].split() for j in range(nb)])); i += nb + 1
    ef = float(re.findall(r'E-fermi :\s+([-\d.]+)', open(path + '/OUTCAR').read())[-1])
    return ks, ef

names = {(0,0,0): 'Γ', (0.5,0,0): 'X₁', (0,0.5,0): 'X₂', (0,0,0.5): 'X₃',
         (0.5,0.5,0): 'M₁', (0,0.5,0.5): 'M₂', (0.5,0,0.5): 'M₃', (0.5,0.5,0.5): 'R'}
cases = [('diamond64/pbe', 'Perfect diamond (64)'),
         ('vacancy63/pbe', 'Vacancy, spin-paired'), ('vacancy63/pbe_spin', 'Vacancy, triplet'),
         ('split65/pbe', 'Split interstitial, spin-paired'), ('split65/pbe_spin', 'Split interstitial, triplet')]
cmap = LinearSegmentedColormap.from_list('occ', ['#c9c7bf', '#e0a020', '#1f5fa8'])  # empty -> half -> full
fig, axes = plt.subplots(1, 5, figsize=(17, 6.2), sharey=True, gridspec_kw={'width_ratios': [4, 8, 8, 8, 8]})
for ax, (path, title) in zip(axes, cases):
    ks, ef = read(path)
    spin = len(ks[0][1][0]) == 5
    for ik, (kv, rows) in enumerate(ks):
        for r in rows:
            for s in ([0, 1] if spin else [0]):
                e = float(r[1 + s]) - ef
                if not -3 <= e <= 3: continue
                occ = float(r[3 + s] if spin else r[2])
                x0 = ik + (0.05 if s == 0 else 0.52) if spin else ik + 0.12
                w = 0.43 if spin else 0.76
                ax.plot([x0, x0 + w], [e, e], color=cmap(occ), lw=2.4 if 0.02 < occ < 0.98 else 1.6, solid_capstyle='butt')
        ax.axvline(ik, color='#e5e4de', lw=0.8, zorder=0)
    ax.axhline(0, color='#a8501f', lw=1, ls='--')
    ax.set_xticks([i + 0.5 for i in range(len(ks))])
    ax.set_xticklabels([names.get(tuple(round(x, 2) for x in kv), str(kv)) for kv, _ in ks], fontsize=9)
    ax.set_xlim(0, len(ks)); ax.set_title(title, fontsize=11)
    if spin: ax.text(0.02, 0.985, 'each k: left = spin up, right = spin down', transform=ax.transAxes, fontsize=8, va='top', color='#666')
    for sp in ['top', 'right']: ax.spines[sp].set_visible(False)
axes[0].set_ylabel('E − E_F (eV)')
axes[0].set_ylim(-3, 3)
fig.text(0.5, 0.005, 'Colour = occupation: blue full, grey empty, amber partly filled (thicker line). Dashed = Fermi level. PBE, VASP, 2×2×2 k-mesh (irreducible + equivalent points).', ha='center', fontsize=9, color='#444')
fig.suptitle('Band energies near the Fermi level, 64-atom diamond cells', fontsize=13, y=0.99)
fig.tight_layout(rect=(0, 0.03, 1, 0.97))
fig.savefig(sys.argv[1], dpi=150)
