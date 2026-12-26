# SPDX-FileCopyrightText: 2026 The OpenSn Authors <https://open-sn.github.io/opensn/>
# SPDX-License-Identifier: MIT

"""Radial transport with signed Legendre moments and a white boundary."""

import ctypes as ct
from pathlib import Path
import sys
import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
import generate_1d as gen

ells = np.array([0, 1, 2, 2, 3, 3])


def tracks(bounds, nb, npole):
    def gauss(n):
        x, w = np.polynomial.legendre.leggauss(n)
        return (1 + x) / 2, w / 2

    # Integrate axial cosine by theta, exploiting z and tangential evenness.
    y, wy = gauss(npole)
    th = y * np.pi / 2
    u, wu = gauss(nb)
    offset = [0]
    weight = []
    rings = []
    lengths = []
    basis = []
    for a, (lo, hi) in enumerate(zip(bounds[:-1], bounds[1:])):
        ii = np.arange(a, len(bounds) - 1)
        idx = np.r_[ii[::-1], ii]
        # b is the impact parameter. Remove tangent square-root singularities.
        for b, db in zip(hi - (hi - lo) * u * u, 2 * u * wu * (hi - lo)):
            r = bounds[a:].copy()
            r[0] = b
            x = np.sqrt((r - b) * (r + b))
            dx = np.diff(x)
            # Segment averages of cos(phi), cos(2phi), cos(3phi).
            c1 = np.diff(r) / dx
            c2 = 1 - 2 * b * np.diff(np.arctan2(x, b)) / dx
            c3 = c1 * (1 - 4 * b * b / (r[1:] * r[:-1]))
            for angle, w in zip(th, wy * np.pi / 2):
                s, z = np.sin(angle), np.cos(angle)
                Y = np.stack(
                    [
                        np.ones_like(dx),
                        np.sqrt(3) * s * c1,
                        np.full_like(dx, np.sqrt(5) * (0.5 * (3 * z * z - 1))),
                        np.sqrt(15) / 2 * s * s * c2,
                        np.sqrt(21 / 8) * s * (5 * z * z - 1) * c1,
                        np.sqrt(35 / 8) * s**3 * c3,
                    ],
                    axis=1,
                )
                basis.append(np.vstack([Y[::-1] * (-1.0) ** ells, Y]))
                weight.append(2 * db * w * s * s)
                lengths.append(np.r_[dx[::-1], dx] / s)
                rings.append(idx)
                offset.append(offset[-1] + len(idx))
    lengths = np.concatenate(lengths)
    rings = np.concatenate(rings)
    V = np.bincount(rings, lengths * np.repeat(weight, np.diff(offset)))
    return (
        np.array(offset, np.int32),
        np.array(weight),
        rings.astype(np.int32),
        lengths,
        np.vstack(basis),
        V,
    )


def response(total, tr, nm):
    offset, w, r, d, Y, V = tr
    ng, nr = total.shape
    out = np.empty((ng, nr * nm, nr * nm))
    f = ct.CDLL(str(Path("chord.so").resolve())).response
    args = [offset, w, r, d, np.ascontiguousarray(Y[:, :nm]), V, np.ascontiguousarray(total), out]
    f.argtypes = [ct.c_int] * 4 + [ct.c_void_p] * len(args)
    f.restype = None
    f(ng, nr, nm, len(w), *(v.ctypes.data for v in args))
    # For each source basis vector, integrate total collisions over the pin.
    loss = (total * V)[:, None, :] @ out[:, ::nm, :]
    expected = np.zeros(nr * nm)
    expected[::nm] = V
    err = np.max(abs(loss - expected) / np.repeat(V, nm))
    if err >= 1.0e-9:
        raise ValueError(f"Response balance error {err}")
    return out, err


def solve(case, n, L, mesh, nb, npole, inputs):
    radii = [0] + [r for _, r in gen.radial(case)[0]]
    counts = [mesh, max(1, mesh // 12), max(2, mesh // 4), mesh]
    bounds = np.concatenate(
        [np.linspace(a, b, c, endpoint=False) for a, b, c in zip(radii, radii[1:], counts)]
        + [[radii[-1]]]
    )
    bounds[:mesh] = radii[1] * (1 - (1 - np.arange(mesh) / mesh) ** 2)
    imat = np.repeat(np.arange(4), counts)
    nr = len(imat)
    starts = np.cumsum([0] + counts)
    mats = [slice(a, b) for a, b in zip(starts[:-1], starts[1:])]
    T, A, S, chi, nu = inputs
    nm = np.count_nonzero(ells <= max(0, L))
    tr = tracks(bounds, nb, npole)
    V = tr[-1]
    area_err = np.max(abs(V / (np.pi * np.diff(bounds**2)) - 1))
    if area_err > 1.0e-8:
        raise ValueError(f"Invalid track volumes {area_err}")
    R, err = response(T[imat].T, tr, nm)
    # Homogeneous additive correction enforces integrated energy balance.
    # Fixed points of the actual transport map are unchanged. Check with
    # a fresh unaccelerated sweep, including higher moments, before exit.
    B = np.array([np.diag(t) - s[:, :, 0].T for t, s in zip(T, S)])
    inv = np.linalg.inv(np.einsum("m,mij->ij", np.add.reduceat(V, starts[:-1]), B))
    scatter = np.ascontiguousarray(S[:, :, :, : max(L, 0) + 1].transpose(0, 3, 2, 1))
    phi = np.zeros((n, nr, nm))
    phi[:, :, 0] = (inv @ chi)[:, None]

    def production(p):
        return nu @ p[:, mats[0], 0]

    def integrals(p):
        return np.add.reduceat(p[:, :, 0] * V, starts[:-1], axis=1)

    def defect(p):
        return chi - sum(b @ y for b, y in zip(B, integrals(p).T))

    def sweep(p):
        q = np.empty_like(p)
        for i, sl in enumerate(mats):
            for j, l in enumerate(ells[:nm]):
                q[:, sl, j] = scatter[i, l] @ p[:, sl, j]
        y = production(p)
        q[:, mats[0], 0] += chi[:, None] * (y / (y @ V[mats[0]]))
        return (R @ q.reshape(n, -1, 1)).reshape(p.shape)

    trace = []
    for it in range(1, 501):
        nxt = sweep(phi)
        residual = np.linalg.norm(nxt - phi) / np.linalg.norm(phi)
        k = production(phi) @ V[mats[0]]
        trace.append([it, k, residual])
        if residual < 2e-11:
            break
        nxt[:, :, 0] += (inv @ defect(nxt))[:, None]
        phi = nxt
    else:
        raise RuntimeError(trace[-5:])
    bal = np.linalg.norm(defect(nxt), 1)
    if not (bal < 1e-8 and np.all(phi[:, :, 0] > 0)):
        raise ValueError(f"Invalid pin solution, balance {bal}")
    return k, integrals(phi).T
