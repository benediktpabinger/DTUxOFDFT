"""Largest differences between two npz files with the same keys (relative to the largest value of each array).

  python compare.py a.npz b.npz [label]   ->  one line per array kind, and the worst overall
"""
import sys
from collections import defaultdict

import numpy as np

a, b = np.load(sys.argv[1]), np.load(sys.argv[2])
worst = defaultdict(lambda: (0.0, 0.0, ""))
for k in a.files:
    if k == "seconds" or a[k].dtype.kind not in "fc" or k not in b.files:
        continue
    x, y = np.asarray(a[k], float), np.asarray(b[k], float)
    if x.shape != y.shape:
        print("SHAPE", k, x.shape, y.shape)
        continue
    d = float(np.abs(x - y).max(initial=0))
    rel = d / max(float(np.abs(x).max(initial=0)), 1e-300)
    kind = k.split("_", 1)[1].rstrip("0123456789").rstrip("_") if "_" in k else k
    if rel >= worst[kind][1]:
        worst[kind] = (d, rel, k)
for kind, (d, rel, k) in sorted(worst.items()):
    print(f"{sys.argv[3] if len(sys.argv) > 3 else ''} {kind:24s} max abs {d:.2e}  rel {rel:.2e}  ({k})")
print("missing in b:", sorted(set(a.files) - set(b.files))[:5], " in a:", sorted(set(b.files) - set(a.files))[:5])
if "seconds" in a.files and "seconds" in b.files:
    print(f"time {float(a['seconds']):.0f} s -> {float(b['seconds']):.0f} s")
