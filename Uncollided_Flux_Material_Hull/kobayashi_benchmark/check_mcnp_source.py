"""Is the MCNP deck's source the full 10 cm cube? Its SDEF samples a sphere of radius 5*sqrt(2)
around (5, 5, 5) and rejects points outside cell 1, so the corners of the cube (beyond 7.07 cm from
its centre) emit nothing, and FM 1000 renormalizes the total to 1000. This script compares, at
points far from the source, the flux of the full cube with that of the clipped source of the same
total."""
import os
import sys
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import kobayashi_reference as k

n = int(sys.argv[1]) if len(sys.argv) > 1 else 40
h = 10.0 / n
c = (np.arange(n) + 0.5) * h
X, Y, Z = np.meshgrid(c, c, c, indexing="ij")
oct_pts = np.stack([X.ravel(), Y.ravel(), Z.ravel()], axis=1)  # first-octant source cube [0,10]^3
inside_sphere = np.linalg.norm(oct_pts - 5.0, axis=1) <= 5.0 * np.sqrt(2.0)
frac = inside_sphere.mean()
signs = np.array([[sx, sy, sz] for sx in (-1, 1) for sy in (-1, 1) for sz in (-1, 1)], float)
print(f"grid {n}^3 per octant, sampled-volume fraction {frac:.6f} (exact cube-sphere fraction)")
for r in [(5, 55, 5), (5, 95, 5), (55, 55, 5), (5, 95, 35), (35, 95, 35), (55, 95, 35)]:
    r = np.asarray(r, float)
    full = clipped = 0.0
    for s in signs:
        p = oct_pts * s
        d2 = np.sum((p - r) ** 2, axis=1)
        kern = np.exp(-k.optical_depth(r, p)) / d2
        full += kern.sum()
        clipped += kern[inside_sphere].sum()
    full *= h**3 / (4 * np.pi)
    clipped *= h**3 / (4 * np.pi) / frac
    print(f"{str(tuple(int(v) for v in r)):14s} full {full:.6e}  "
          f"clipped/full {clipped / full:.5f}", flush=True)
