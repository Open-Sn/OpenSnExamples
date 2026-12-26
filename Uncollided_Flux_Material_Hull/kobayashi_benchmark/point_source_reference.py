#!/usr/bin/env python3
"""Exact uncollided flux of the n^3 Gauss point sources that stand for the source cube.

The OpenSn runs of kobayashi3_real.py replace the 10 cm source cube by n^3 point sources; their
uncollided flux has two errors: the source quadrature (point sources instead of the cube) and the
spatial discretization. This script gives the first alone: the exact flux of the same point
sources (with their images across the reflecting planes, i.e. the unfolded sources of
[-10, 10]^3), sum_k S_k exp(-tau_k) / (4 pi r_k^2), with the exact optical depth of
kobayashi_reference.py, at the samples of kobayashi3_real.py (Table 4 points, lines 3A/3B/3C and
centreline, box averages with m = 4 and 8 Gauss points per direction). Uses the plain tensor rule
(the split of the points that fall on mesh faces, 2e-2 cm, changes the flux by O(1e-6)).

A sample that coincides with a source is infinite: for odd n the Table 4 point (5, 5, 5) is the
centre node, and the line 3A (x = z = 5) passes through the nodes (5, y, 5) of odd n. Such values
are written as null; the box (5, 5, 5) of the point sources has an integrable singularity
that Gauss sampling does not resolve, so it is written as null too.

Usage: python3 point_source_reference.py [--n 2 3 4 6 8] [--out reference/ps_reference.json]
"""
import argparse
import json
import math
import os
import sys

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import kobayashi_reference as k  # noqa: E402

H = 0.5
CENTERLINE = np.array([(5, 5, 5), (5, 55, 5), (35, 55, 5), (35, 55, 35), (35, 95, 35)], float)
POINTS = np.array([p for p, *_ in k.TABLE4], float)


def unfolded_sources(n):
    x, w = np.polynomial.legendre.leggauss(n)
    nodes = 5.0 * x + 5.0
    p = np.array(np.meshgrid(nodes, nodes, nodes, indexing="ij")).reshape(3, -1).T
    s = np.einsum("i,j,k->ijk", w, w, w).ravel() * 1000.0 / 8.0
    signs = np.array([(a, b, c) for a in (1, -1) for b in (1, -1) for c in (1, -1)], float)
    return (p[None, :, :] * signs[:, None, :]).reshape(-1, 3), np.tile(s, 8)


def flux(r, p, s):
    d2 = np.sum((p - r) ** 2, axis=1)
    if np.any(d2 < 1e-20):
        return None
    tau = k.optical_depth(np.asarray(r, float), p)
    return float(np.sum(s * np.exp(-tau) / (4.0 * math.pi * d2)))


def samples():
    xs = np.arange(H / 2, 60.0, H)
    ys = np.arange(H / 2, 100.0, H)
    groups = {"points": POINTS,
              "line_3A": np.stack([np.full_like(ys, 5.0), ys, np.full_like(ys, 5.0)], 1),
              "line_3B": np.stack([xs, np.full_like(xs, 55.0), np.full_like(xs, 5.0)], 1),
              "line_3C": np.stack([xs, np.full_like(xs, 95.0), np.full_like(xs, 35.0)], 1)}
    pts = []
    for a, b in zip(CENTERLINE[:-1], CENTERLINE[1:]):
        length = np.linalg.norm(b - a)
        s = np.arange(0.125, length, 0.25)
        pts.append(a + np.outer(s / length, b - a))
    groups["centre"] = np.concatenate(pts)
    return groups


def box_average(center, m, p, s):
    if all(c < 10.0 for c in center):
        return None
    x, w = np.polynomial.legendre.leggauss(m)
    total = 0.0
    for i in range(m):
        for j in range(m):
            for l in range(m):
                r = np.asarray(center, float) + 5.0 * np.array([x[i], x[j], x[l]])
                total += w[i] * w[j] * w[l] / 8.0 * flux(r, p, s)
    return total


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--n", type=int, nargs="+", default=[2, 3, 4, 6, 8])
    parser.add_argument("--out", default=os.path.join(HERE, "reference", "ps_reference.json"))
    args = parser.parse_args()
    out = {}
    for n in args.n:
        p, s = unfolded_sources(n)
        entry = {name: [flux(r, p, s) for r in pts] for name, pts in samples().items()}
        for m in (4, 8):
            entry[f"boxes_m{m}"] = [box_average(c, m, p, s) for c in POINTS]
        out[str(n)] = entry
        rel = [v / ref - 1 if v else None for v, (_, ref, _, _) in zip(entry["points"], k.TABLE4)]
        print(f"n={n}: Table 4 points, rel. diff. of the point-source flux to the analytic "
              f"case i: " + " ".join("--" if r is None else f"{r:+.1e}" for r in rel), flush=True)
    json.dump(out, open(args.out, "w"))
    print("wrote", args.out)


if __name__ == "__main__":
    main()
