# SPDX-FileCopyrightText: 2026 The OpenSn Authors <https://open-sn.github.io/opensn/>
# SPDX-License-Identifier: MIT

"""Make transport libraries from local OpenMC cells and slabs."""

from pathlib import Path
import sys
import shutil
import numpy as np
import h5py
from pin import solve, gen

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
import collapse as c

# Structural materials retain the direct spectrum-weighted 361-to-70 collapse.
SOURCES = {
    "h8": {"axial": [2, 3, 6, 17, 18]},
    "g8": {"poison": [1, 2, 15], "axial": [6, 17, 18]},
    "outer": {"vessel": [2, 8]},
    "baffle": {"baffle": [2, 116, 216]},
    "absorber": {"absorber": [3]},
}


def structural(h, tag):
    for name, ids in SOURCES[tag].items():
        with h5py.File(Path(name) / "mgxs.h5") as src, np.load(Path(name) / "spectra.npz") as flux:
            edges = c.casmo_edges(src)
            energies = src.attrs["group structure"][::-1][edges][::-1]
            if "energy_groups" not in h.attrs:
                h.attrs.update(src.attrs)
                h.attrs["energy_groups"] = 70
                h.attrs["group structure"] = energies
            np.testing.assert_array_equal(energies, h.attrs["group structure"])
            for mid in ids:
                mat = f"mat{mid}"
                c.collapse(src[mat], h.create_group(mat), flux[mat], edges)


def load(path, ids, n):
    with h5py.File(path) as h:
        data = [h[f"mat{i}/566K"] for i in ids]
        total = np.array([d["total"][:] for d in data])
        absorption = np.array([d["absorption"][:] for d in data])
        matrix = np.array([d["scatter_data/scatter_matrix"][:].reshape(n, n, 4) for d in data])
        if not (np.all(total > 0) and np.all(matrix[:, :, :, 0] >= 0)):
            raise ValueError(f"Invalid cross sections in {path}")
        return total, absorption, matrix, data[0]["chi"][:], data[0]["nu-fission"][:]


def weight(h, mid, w):
    d = h[f"mat{mid}/566K"]
    for k in d:
        if k == "chi":
            continue
        if k == "scatter_data":
            a = d[k]["scatter_matrix"]
            a[:] = (a[:].reshape(len(w), -1) * w[:, None]).ravel()
        else:
            d[k][:] = d[k][:] * w


def build(case, tag, orders):
    ids = gen.radial(case)[1]
    src = Path(case)

    def collapse(edges, name, flux):
        with (
            h5py.File(src / "mgxs.h5") as h,
            np.load(src / "spectra.npz") as mc,
            h5py.File(name, "w") as f,
        ):
            f.attrs.update(h.attrs)
            f.attrs["group structure"] = h.attrs["group structure"][::-1][edges][::-1]
            f.attrs["energy_groups"] = len(edges) - 1
            for m in h:
                p = flux[m] if m in flux else mc[m]
                c.collapse(h[m], f.create_group(m), p, edges)

    # Unpack sparse OpenMC scattering for the 600-group response calculation.
    collapse(list(range(601)), tag + "600.h5", {})
    with h5py.File("baffle_70.h5") as h, h5py.File(tag + "600.h5") as fine:
        E = h.attrs["group structure"][::-1]
        X = fine.attrs["group structure"][::-1]
        edges = np.flatnonzero(np.isin(X, E))
        np.testing.assert_array_equal(X[edges], E)
    ref, flux = solve(case, 600, 3, 24, 12, 12, load(tag + "600.h5", ids, 600))
    target = np.add.reduceat(flux, edges[:-1], axis=1)
    collapse(edges, tag + "70.h5", dict(zip([f"mat{i}" for i in ids], flux)))
    t, a, s, x, n = load(tag + "70.h5", ids, 70)
    np.testing.assert_allclose(target[0] @ n, ref, rtol=1.0e-11)
    loss = (target * t).sum(0) - np.einsum("mi,mij->j", target, s[:, :, :, 0])
    np.testing.assert_allclose(loss, x, atol=2e-10)
    for order in orders:
        equivalent(case, tag, order, ids, ref, target, (t, a, s, x, n))


def equivalent(case, tag, order, ids, ref, target, inputs):
    t, a, s, x, n = inputs
    mu = np.ones_like(target)
    for it in range(60):
        inp = (t * mu, a * mu, s * mu[:, :, None, None], x, n * mu[0])
        k, f = solve(case, 70, order, 12, 10, 10, inp)
        # Fix the free group scalar by matching cell-integrated flux.
        new = target / f * (f.sum(0) / target.sum(0))
        step = np.max(abs(new / mu - 1))
        err = np.max(abs(mu * f / target - 1))
        if step < 2e-8 and err < 1e-7:
            break
        mu = new
        if not np.all(np.isfinite(mu) & (mu > 0)):
            raise ValueError("Invalid SPH factors")
    else:
        raise ValueError("SPH not converged")
    if abs(k - ref) >= 1e-8:
        raise ValueError("Coarse pin does not preserve fine pin k")
    print(case, order, it + 1, k, err)
    lib = tag + f"_p{order}.h5"
    shutil.copyfile(tag + "70.h5", lib)
    with h5py.File(lib, "r+") as h:
        structural(h, tag)
        for i, factor in zip(ids, mu):
            weight(h, i, factor)
            h[f"mat{i}"].attrs["sph_order"] = order


if __name__ == "__main__":
    for tag in ("baffle", "absorber"):
        with h5py.File(tag + "_70.h5", "w") as h:
            structural(h, tag)
    build("pin16", "h8", [1, 3])
    build("pin24", "g8", [2, 3])
    build("pin31", "outer", [3])
