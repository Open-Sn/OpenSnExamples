"""MCNP-equivalent box averages: the reference box averages (reference/boxes_b8.json, full source
cube) times the ratio clipped/full of the box average, where the clipped source is the MCNP deck's
(cube inside the sphere of radius 5*sqrt(2) about (5, 5, 5), renormalized to the same total). The
ratio is computed with a midpoint source grid and a 2x2x2 Gauss rule in the box; boxes that touch
the source are left out (the midpoint rule is not accurate there)."""
import json
import os
import sys
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import kobayashi_reference as k

n = 30
h = 10.0 / n
c = (np.arange(n) + 0.5) * h
X, Y, Z = np.meshgrid(c, c, c, indexing="ij")
src = np.stack([X.ravel(), Y.ravel(), Z.ravel()], axis=1)
keep = np.linalg.norm(src - 5.0, axis=1) <= 5.0 * np.sqrt(2.0)
frac = keep.mean()
signs = np.array([[a, b, d] for a in (-1, 1) for b in (-1, 1) for d in (-1, 1)], float)
g, w = np.polynomial.legendre.leggauss(2)
ref = {tuple(r["box_center"]): r
       for r in json.load(open(os.path.join(HERE, "reference", "boxes_b8.json")))["rows"]}
rows = []
for center, mcnp, err in k.MCNP_BOXES:
    if center in ((5, 5, 5), (5, 15, 5)):
        continue
    full = clip = 0.0
    for xi, wi in zip(g, w):
        for yj, wj in zip(g, w):
            for zk, wk in zip(g, w):
                r = np.asarray(center, float) + 5.0 * np.array([xi, yj, zk])
                ww = wi * wj * wk
                for s in signs:
                    p = src * s
                    kern = np.exp(-k.optical_depth(r, p)) / np.sum((p - r) ** 2, axis=1)
                    full += ww * kern.sum()
                    clip += ww * kern[keep].sum()
    ratio = clip / full / frac
    ours = ref[center]["value"] * ratio
    rows.append(dict(box_center=center, ratio=ratio, mcnp_equivalent=ours, mcnp=mcnp,
                     mcnp_rel_err=err, rel_diff=ours / mcnp - 1.0))
    print(f"{str(center):14s} ratio {ratio:.5f}  ours(clipped) {ours:.6e}  mcnp {mcnp:.5e}  "
          f"rel {ours / mcnp - 1:+.1e}  (mcnp err {err})", flush=True)
json.dump(rows, open("boxes_mcnp_source.json", "w"), indent=1)
