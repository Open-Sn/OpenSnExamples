"""Reference uncollided flux of Kobayashi problem 3, case i, on slices and lines, for figures.

Slices (0.5 cm cell centres, so no point lies on the source faces): z = 5 and z = 35 (x-y planes,
x in [0, 60], y in [0, 100]) and x = 35 (y-z plane). Lines: the benchmark's 3A (x = z = 5, along y),
3B (y = 55, z = 5, along x) and 3C (y = 95, z = 35, along x), and the duct centreline of Woodsford,
Ragusa and Morel (2026), 150 cm from (5, 5, 5) through the four legs to (35, 95, 35).
Output: reference/fields.npz. One thread; run with nice.
"""
import os
import sys
import time
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import kobayashi_reference as k

ORDER = 8
h = 0.5
xs = np.arange(h / 2, 60.0, h)
ys = np.arange(h / 2, 100.0, h)
zs = np.arange(h / 2, 60.0, h)
CENTERLINE = np.array([(5, 5, 5), (5, 55, 5), (35, 55, 5), (35, 55, 35), (35, 95, 35)], float)


def evaluate(points):
    out = np.empty(len(points))
    t = time.time()
    for i, p in enumerate(points):
        out[i] = k.flux(p, ORDER)
    print(f"  {len(points)} points, {time.time() - t:.0f} s", flush=True)
    return out


def centreline(ds=0.25):
    s_all, pts = [], []
    s0 = 0.0
    for a, b in zip(CENTERLINE[:-1], CENTERLINE[1:]):
        length = np.linalg.norm(b - a)
        s = np.arange(ds / 2, length, ds)
        pts.append(a + np.outer(s / length, b - a))
        s_all.append(s0 + s)
        s0 += length
    return np.concatenate(s_all), np.concatenate(pts)


data = {"xs": xs, "ys": ys, "zs": zs}
for name, line in (
        ("3A", np.stack([np.full_like(ys, 5.0), ys, np.full_like(ys, 5.0)], 1)),
        ("3B", np.stack([xs, np.full_like(xs, 55.0), np.full_like(xs, 5.0)], 1)),
        ("3C", np.stack([xs, np.full_like(xs, 95.0), np.full_like(xs, 35.0)], 1))):
    print("line", name, flush=True)
    data[f"line_{name}"] = evaluate(line)
s, pts = centreline()
print("centreline", flush=True)
data["centre_s"] = s
data["centre"] = evaluate(pts)
np.savez(os.path.join(HERE, "reference", "fields.npz"), **data)
for name, (a, b, fixed) in (("z5", (xs, ys, ("z", 5.0))), ("z35", (xs, ys, ("z", 35.0))),
                            ("x35", (ys, zs, ("x", 35.0)))):
    print("slice", name, flush=True)
    A, B = np.meshgrid(a, b, indexing="ij")
    if fixed[0] == "z":
        pts = np.stack([A.ravel(), B.ravel(), np.full(A.size, fixed[1])], 1)
    else:
        pts = np.stack([np.full(A.size, fixed[1]), A.ravel(), B.ravel()], 1)
    data[f"slice_{name}"] = evaluate(pts).reshape(A.shape)
    np.savez(os.path.join(HERE, "reference", "fields.npz"), **data)
print("done")
