#!/usr/bin/env python3
"""Reference uncollided flux of Kobayashi problem 3 (dog-leg duct), with the benchmark's volume
source.

NEA/NSC/DOC(2000)4, problem 3: one eighth of the problem, [0, 60] x [0, 100] x [0, 60] cm, with
reflecting planes x = 0, y = 0, z = 0 and vacuum elsewhere. A source of 1 /cm^3/s fills the cube
[0, 10]^3. Total cross sections: 0.1 /cm in the source and the shield, 1e-4 /cm in the duct.
Case i (pure absorber): the total flux is the uncollided flux, computed here by integration.

The reflecting planes are unfolded: the source becomes the cube [-10, 10]^3 and the cross section
is sigma(|x|, |y|, |z|). The optical depth of a segment is exact: the segment is cut where it
crosses the planes x = 0, y = 0, z = 0, each piece is reflected into the first octant and clipped
against the four boxes of the duct.

Point outside the source: the directions that reach the source are parametrized by the points p
of the faces of the source cube that face the point r,

    phi(r) = 1 / (4 pi) sum_faces int_face  cos(theta) / |p - r|^2
             exp(-tau(r, p)) (1 - exp(-sigma_s chord(p))) / sigma_s  dA,

where chord(p) is the length of the source cube behind p along the direction from r. Each face is
integrated with Gauss-Legendre on a grid graded towards the foot of the perpendicular from r.

Point inside the source: the source cube is convex and homogeneous, so

    phi(r) = 1 / (4 pi) int_{4 pi} (1 - exp(-sigma_s L(Omega))) / sigma_s dOmega,

with L the distance from r to the boundary of the cube along -Omega, integrated over the six faces
of the direction cube (gnomonic coordinates).

Box averages: tensor Gauss-Legendre points in the box (the material is uniform in each box of the
benchmark's 10 cm grid).

Usage:
    python3 kobayashi_reference.py points [--order N]     the 21 points of Table 4
    python3 kobayashi_reference.py boxes [--box-order M]  averages over the 21 boxes of MCNP
"""

import argparse
import json
import math
import sys

import numpy as np

SIGMA_SHIELD = 0.1
SIGMA_DUCT = 1.0e-4
SIGMA_SOURCE = 0.1
SOURCE_DENSITY = 1.0
SOURCE_HALF = 10.0  # unfolded source cube [-10, 10]^3
DUCT = np.array([
    [[0.0, 10.0, 0.0], [10.0, 50.0, 10.0]],
    [[0.0, 50.0, 0.0], [30.0, 60.0, 10.0]],
    [[30.0, 50.0, 0.0], [40.0, 60.0, 30.0]],
    [[30.0, 50.0, 30.0], [40.0, 100.0, 40.0]],
])

# Table 4 of NSC/DOC(2000)4: point, case i analytic flux, case ii GMVP flux and FSD (%).
TABLE4 = [
    ((5, 5, 5), 5.95659e0, 8.61578e0, 0.044),
    ((5, 15, 5), 1.37185e0, 2.16130e0, 0.010),
    ((5, 25, 5), 5.00871e-1, 8.93784e-1, 0.008),
    ((5, 35, 5), 2.52429e-1, 4.78052e-1, 0.008),
    ((5, 45, 5), 1.50260e-1, 2.89424e-1, 0.009),
    ((5, 55, 5), 9.91726e-2, 1.92698e-1, 0.010),
    ((5, 65, 5), 4.22623e-2, 1.04982e-1, 0.077),
    ((5, 75, 5), 1.14703e-2, 3.37544e-2, 0.107),
    ((5, 85, 5), 3.24662e-3, 1.08158e-2, 0.163),
    ((5, 95, 5), 9.48324e-4, 3.39632e-3, 0.275),
    ((15, 55, 5), 2.45041e-2, 6.72147e-2, 0.019),
    ((25, 55, 5), 4.54477e-3, 2.21799e-2, 0.028),
    ((35, 55, 5), 1.42960e-3, 9.90646e-3, 0.033),
    ((45, 55, 5), 2.64846e-4, 3.39066e-3, 0.195),
    ((55, 55, 5), 9.14210e-5, 1.05629e-3, 0.327),
    ((5, 95, 35), 3.27058e-5, 3.44804e-4, 0.793),
    ((15, 95, 35), 2.68415e-5, 2.91825e-4, 0.659),
    ((25, 95, 35), 1.70019e-5, 2.05793e-4, 0.529),
    ((35, 95, 35), 3.37981e-5, 2.62086e-4, 0.075),
    ((45, 95, 35), 6.04893e-6, 1.05367e-4, 0.402),
    ((55, 95, 35), 3.36460e-6, 4.44962e-5, 0.440),
]

# MCNP (1e13 histories) averages over the 10 cm boxes holding the points, case i, with the 1-sigma
# relative error (Hanus et al. 2019, Table 8; values from the MCNP output).
MCNP_BOXES = [
    ((5, 5, 5), 5.18720e0, 0.0000),
    ((5, 15, 5), 1.43212e0, 0.0000),
    ((5, 25, 5), 5.02923e-1, 0.0000),
    ((5, 35, 5), 2.52417e-1, 0.0000),
    ((5, 45, 5), 1.50064e-1, 0.0000),
    ((5, 55, 5), 9.89941e-2, 0.0000),
    ((5, 65, 5), 4.51502e-2, 0.0000),
    ((5, 75, 5), 1.21840e-2, 0.0000),
    ((5, 85, 5), 3.43559e-3, 0.0000),
    ((5, 95, 5), 1.00084e-3, 0.0000),
    ((15, 55, 5), 3.34409e-2, 0.0000),
    ((25, 55, 5), 4.93405e-3, 0.0000),
    ((35, 55, 5), 1.48845e-3, 0.0000),
    ((45, 55, 5), 3.55176e-4, 0.0000),
    ((55, 55, 5), 9.62717e-5, 0.0001),
    ((5, 95, 35), 3.57931e-5, 0.0001),
    ((15, 95, 35), 2.93560e-5, 0.0002),
    ((25, 95, 35), 1.82746e-5, 0.0002),
    ((35, 95, 35), 2.51281e-5, 0.0002),
    ((45, 95, 35), 1.02846e-5, 0.0003),
    ((55, 95, 35), 3.63964e-6, 0.0004),
]


def duct_length(a, b):
    """Length inside the duct boxes of the first-octant segments a -> b; a, b of shape (n, 3)."""
    d = b - a
    total = np.zeros(a.shape[0])
    with np.errstate(divide="ignore", invalid="ignore"):
        inv = 1.0 / d
    for lower, upper in DUCT:
        t0 = (lower - a) * inv
        t1 = (upper - a) * inv
        tmin = np.minimum(t0, t1)
        tmax = np.maximum(t0, t1)
        # Components with d = 0: inside the slab -> (-inf, inf), outside -> empty.
        flat = d == 0.0
        inside = (a >= lower) & (a <= upper)
        tmin = np.where(flat, np.where(inside, -np.inf, np.inf), tmin)
        tmax = np.where(flat, np.where(inside, np.inf, -np.inf), tmax)
        enter = np.maximum(tmin.max(axis=1), 0.0)
        leave = np.minimum(tmax.min(axis=1), 1.0)
        total += np.maximum(leave - enter, 0.0)
    return total * np.linalg.norm(d, axis=1)


def optical_depth(r, p):
    """Optical depth between the point r (first octant) and the points p (n, 3), unfolded."""
    p = np.atleast_2d(p)
    n = p.shape[0]
    d = r[None, :] - p
    length = np.linalg.norm(d, axis=1)
    # Split parameters where a coordinate crosses zero (t in (0, 1)).
    with np.errstate(divide="ignore", invalid="ignore"):
        t = -p / d
    t = np.where((t > 0.0) & (t < 1.0) & np.isfinite(t), t, 0.0)
    cuts = np.sort(np.concatenate([np.zeros((n, 1)), t, np.ones((n, 1))], axis=1), axis=1)
    duct = np.zeros(n)
    for k in range(4):
        t0 = cuts[:, k:k + 1]
        t1 = cuts[:, k + 1:k + 2]
        a = p + t0 * d
        b = p + t1 * d
        mid = 0.5 * (a + b)
        sign = np.where(mid < 0.0, -1.0, 1.0)
        piece = (t1 - t0)[:, 0] > 0.0
        if np.any(piece):
            duct[piece] += duct_length((a * sign)[piece], (b * sign)[piece])
    return SIGMA_SHIELD * length - (SIGMA_SHIELD - SIGMA_DUCT) * duct


def graded_nodes(lo, hi, foot, scale, order, max_width=None):
    """Gauss-Legendre nodes and weights on [lo, hi], graded towards foot (clipped to [lo, hi]),
    with sub-intervals no wider than max_width."""
    x, w = np.polynomial.legendre.leggauss(order)
    breaks = {lo, hi}
    f = min(max(foot, lo), hi)
    breaks.add(f)
    h = max(scale, 1.0e-3) * 0.5
    while h < (hi - lo):
        for s in (f - h, f + h):
            if lo < s < hi:
                breaks.add(s)
        h *= 2.0
    if max_width:
        breaks.update(np.linspace(lo, hi, int(math.ceil((hi - lo) / max_width)) + 1).tolist())
    breaks = sorted(breaks)
    nodes, weights = [], []
    for a, b in zip(breaks[:-1], breaks[1:]):
        if b - a <= 0.0:
            continue
        nodes.append(0.5 * (b - a) * x + 0.5 * (a + b))
        weights.append(0.5 * (b - a) * w)
    return np.concatenate(nodes), np.concatenate(weights)


def chord_in_source(p, omega):
    """Length of the source cube [-H, H]^3 from p (on its boundary) along omega, away from r."""
    with np.errstate(divide="ignore", invalid="ignore"):
        inv = 1.0 / omega
        t0 = (-SOURCE_HALF - p) * inv
        t1 = (SOURCE_HALF - p) * inv
    tmax = np.where(omega == 0.0, np.inf, np.maximum(t0, t1))
    return np.maximum(tmax.min(axis=1), 0.0)


FACE_PANEL = 1.0  # largest Gauss sub-interval on a source face (cm)


def flux_outside(r, order=8):
    """Uncollided scalar flux at a point r outside the source cube."""
    r = np.asarray(r, dtype=float)
    total = 0.0
    for axis in range(3):
        if r[axis] <= SOURCE_HALF:
            continue
        others = [k for k in range(3) if k != axis]
        dist = r[axis] - SOURCE_HALF
        u, wu = graded_nodes(-SOURCE_HALF, SOURCE_HALF, r[others[0]], dist, order, FACE_PANEL)
        v, wv = graded_nodes(-SOURCE_HALF, SOURCE_HALF, r[others[1]], dist, order, FACE_PANEL)
        uu, vv = np.meshgrid(u, v, indexing="ij")
        ww = np.outer(wu, wv).ravel()
        p = np.empty((uu.size, 3))
        p[:, axis] = SOURCE_HALF
        p[:, others[0]] = uu.ravel()
        p[:, others[1]] = vv.ravel()
        rp = p - r[None, :]
        dist2 = np.einsum("ij,ij->i", rp, rp)
        rlen = np.sqrt(dist2)
        omega = rp / rlen[:, None]  # from r towards the source, continuing through it
        cos_theta = dist / rlen
        tau = optical_depth(r, p)
        chord = chord_in_source(p, omega)
        emitted = (1.0 - np.exp(-SIGMA_SOURCE * chord)) / SIGMA_SOURCE
        total += np.sum(ww * cos_theta / dist2 * np.exp(-tau) * emitted)
    return SOURCE_DENSITY * total / (4.0 * math.pi)


def flux_inside(r, order=16, panels=8):
    """Uncollided scalar flux at a point r inside the source cube (homogeneous, convex)."""
    r = np.asarray(r, dtype=float)
    x, w = np.polynomial.legendre.leggauss(order)
    edges = np.linspace(-1.0, 1.0, panels + 1)
    a = np.concatenate([0.5 * (e1 - e0) * x + 0.5 * (e0 + e1)
                        for e0, e1 in zip(edges[:-1], edges[1:])])
    wa = np.concatenate([0.5 * (e1 - e0) * w for e0, e1 in zip(edges[:-1], edges[1:])])
    aa, bb = np.meshgrid(a, a, indexing="ij")
    ww = np.outer(wa, wa).ravel()
    aa, bb = aa.ravel(), bb.ravel()
    jac = (1.0 + aa**2 + bb**2) ** -1.5
    total = 0.0
    for axis in range(3):
        for sign in (-1.0, 1.0):
            omega = np.empty((aa.size, 3))
            others = [k for k in range(3) if k != axis]
            omega[:, axis] = sign
            omega[:, others[0]] = aa
            omega[:, others[1]] = bb
            omega /= np.linalg.norm(omega, axis=1)[:, None]
            with np.errstate(divide="ignore", invalid="ignore"):
                inv = 1.0 / omega
                t0 = (-SOURCE_HALF - r) * inv
                t1 = (SOURCE_HALF - r) * inv
            length = np.where(omega == 0.0, np.inf, np.maximum(t0, t1)).min(axis=1)
            total += np.sum(ww * jac * (1.0 - np.exp(-SIGMA_SOURCE * length)) / SIGMA_SOURCE)
    return SOURCE_DENSITY * total / (4.0 * math.pi)


def flux(r, order=8):
    r = np.asarray(r, dtype=float)
    if np.all(np.abs(r) < SOURCE_HALF):
        return flux_inside(r, order=2 * order)
    return flux_outside(r, order=order)


def box_average(center, box_order=4, order=8):
    lo = np.asarray(center, dtype=float) - 5.0
    x, w = np.polynomial.legendre.leggauss(box_order)
    nodes = 5.0 * x + 5.0
    weights = 0.5 * w
    total = 0.0
    for i, xi in enumerate(nodes):
        for j, yj in enumerate(nodes):
            for k, zk in enumerate(nodes):
                total += weights[i] * weights[j] * weights[k] * flux(lo + [xi, yj, zk], order)
    return total


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("what", choices=["points", "boxes"])
    parser.add_argument("--order", type=int, default=8, help="Gauss order per face sub-interval")
    parser.add_argument("--box-order", type=int, default=4, help="Gauss order per box direction")
    parser.add_argument("--json", help="write the values to this file")
    args = parser.parse_args()
    rows = []
    if args.what == "points":
        for point, analytic, _, _ in TABLE4:
            value = flux(point, args.order)
            rows.append(dict(point=point, value=value, reference=analytic,
                             rel_diff=value / analytic - 1.0))
            print(f"{str(point):14s} {value:.6e}  table4 {analytic:.5e}  "
                  f"rel {value / analytic - 1:+.2e}",
                  flush=True)
    else:
        for center, mcnp, err in MCNP_BOXES:
            value = box_average(center, args.box_order, args.order)
            rows.append(dict(box_center=center, value=value, mcnp=mcnp, mcnp_rel_err=err,
                             rel_diff=value / mcnp - 1.0))
            print(f"{str(center):14s} {value:.6e}  mcnp {mcnp:.5e} (+-{err:.4f})  "
                  f"rel {value / mcnp - 1:+.2e}",
                  flush=True)
    if args.json:
        with open(args.json, "w") as file:
            json.dump(dict(args=vars(args), rows=rows), file, indent=1)
    return 0


if __name__ == "__main__":
    sys.exit(main())
