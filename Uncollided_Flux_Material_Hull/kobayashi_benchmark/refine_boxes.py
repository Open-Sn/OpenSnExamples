"""Box averages with each 10 cm box split into s^3 sub-boxes, Gauss order m in each, to check the
convergence of boxes whose flux has shadow edges of the duct inside them."""
import json
import os
import sys
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import kobayashi_reference as k

boxes = [(35, 95, 35), (45, 95, 35), (55, 95, 35), (15, 55, 5), (15, 95, 35), (25, 95, 35)]
x, w = np.polynomial.legendre.leggauss(int(sys.argv[2]) if len(sys.argv) > 2 else 6)
s = int(sys.argv[1]) if len(sys.argv) > 1 else 2
mc = {c: v for c, v, _ in k.MCNP_BOXES}
rows = []
for center in boxes:
    lo = np.asarray(center, float) - 5.0
    hsub = 10.0 / s
    nodes = np.concatenate([(i + 0.5 * (x + 1.0)) * hsub for i in range(s)])
    wts = np.concatenate([0.5 * w * hsub / 10.0 for _ in range(s)])
    total = 0.0
    for xi, wi in zip(nodes, wts):
        for yj, wj in zip(nodes, wts):
            for zk, wk in zip(nodes, wts):
                total += wi * wj * wk * k.flux(lo + [xi, yj, zk], 8)
    rows.append(dict(box_center=center, value=total, split=s, order=len(x)))
    print(f"{str(center):14s} split {s} order {len(x)}: {total:.6e}  "
          f"(vs MCNP {total / mc[center] - 1:+.2e})", flush=True)
json.dump(rows, open(os.path.join(HERE, "reference", f"boxes_refined_s{s}_m{len(x)}.json"), "w"),
          indent=1)
