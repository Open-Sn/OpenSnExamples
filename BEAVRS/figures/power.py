# SPDX-FileCopyrightText: 2026 The OpenSn Authors <https://open-sn.github.io/opensn/>
# SPDX-License-Identifier: MIT

"""Align kappa-fission integrals by physical pin coordinates and shared axial edges."""
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parent.parent
PITCH = 1.25984
WIDTH = 21.50364


def fold_h8(full, xy, weights):
    """Average reflections of each pin. An on-axis copy has the same weight twice."""
    i, j = np.rint(xy / PITCH).astype(int).T
    np.testing.assert_allclose(PITCH * np.column_stack((i, j)), xy, atol=1.e-9, rtol=0)
    folded = sum(full[..., 8 + sy * j, 8 + sx * i]
                 for sy in (-1, 1) for sx in (-1, 1)) / 4
    np.testing.assert_allclose(folded @ weights, full.sum(axis=(-2, -1)), rtol=1.e-12)
    return folded


def load(case):
    with np.load(ROOT / "validation" / case / "pin_power.npz") as data:
        xy, z, sn = (data[k] for k in ("xy", "z", "power"))
        assert np.all(np.isfinite(sn)) and sn.min() > 0
        weights = np.where(xy == 0, 1, 2).prod(axis=1)
        np.testing.assert_allclose(sn.sum(axis=0) @ weights, 4 * data["quarter_total"],
                                   rtol=1.e-9, atol=0)
    with np.load(ROOT / "reference" / (case + "_power.npz")) as ref:
        if case == "mid":
            np.testing.assert_array_equal(ref["xy"], xy)
            np.testing.assert_array_equal(ref["images"], weights)
            assert weights.sum() == 193 * 264
            return xy, weights, sn[0], ref["power"], ref["std"]
        assert weights.sum() == 264
        # The reference mesh is [elevation, y, x], with axial edges at fuel ends.
        rz = ref["z"]
        lo, hi = (int(np.argmin(abs(rz - a))) for a in (z[0], z[-1]))
        np.testing.assert_allclose(rz[[lo, hi]], z[[0, -1]], atol=1.e-10, rtol=0)
        full = ref["power"][lo:hi]
        mc = fold_h8(full, xy, weights)
    return xy, weights, (z, sn), (rz[lo:hi + 1], mc)


def core_indices(xy):
    """Map the nonnegative quarter to pin offsets including the assembly gaps."""
    assembly = np.rint(xy / WIDTH).astype(int)
    offset = np.rint((xy - WIDTH * assembly) / PITCH).astype(int)
    np.testing.assert_allclose(WIDTH * assembly + PITCH * offset, xy, atol=1.e-8, rtol=0)
    assert np.all(np.abs(offset) <= 8)
    return assembly * 17 + offset


def assembly_factors(xy, weights, sn, mc):
    positions = (core_indices(xy) + 8) // 17
    result = {}
    for x, y in np.unique(positions, axis=0):
        selected = np.all(positions == (x, y), axis=1)
        count = weights[selected].sum()
        assert count == 264 * (1 if x == 0 else 2) * (1 if y == 0 else 2)
        label = "HGFEDCBA"[x] + str(8 - y)
        result[label] = [np.average(a[selected], weights=weights[selected]) for a in (sn, mc)]
        result[label].append(count // 264)
    return result


def pin_factor(values, weights):
    return values / np.average(values, weights=weights)


def line_power(z, power, weights):
    """Pin linear power relative to the mean over the entire active fuel length."""
    return (power / np.diff(z)[:, None] * (z[-1] - z[0])
            / np.average(power.sum(axis=0), weights=weights))


def common_axial(sn, mc, weights):
    """Sum on common boundaries only. No interpolation across spacer grids."""
    i, j = np.where(np.isclose(sn[0][:, None], mc[0][None, :], rtol=0, atol=1.e-8))
    edges = sn[0][i]
    profiles = []
    for indices, (z, p) in zip([i, j], [sn, mc]):
        assert indices[0] == 0 and indices[-1] == len(z) - 1
        sums = np.add.reduceat(p @ weights, indices[:-1])
        profiles.append(sums / sums.sum() * np.ptp(edges) / np.diff(edges))
    return edges, *profiles


def sampling_errors(xy, weights, sn, mc):
    """Estimated relative standard errors (%) from equal-history OpenMC blocks."""
    with np.load(ROOT / "reference/assembly228_power.npz") as ref:
        blocks = ref["blocks"]
        np.testing.assert_allclose(blocks.mean(axis=0), ref["power"], rtol=1.e-12)
        lo = np.searchsorted(ref["z"], mc[0][0])
        bins = fold_h8(blocks[:, lo:lo + len(mc[1])], xy, weights)
    pins, profiles = [], []
    for block in bins:
        pins.append(pin_factor(block.sum(axis=0), weights))
        profiles.append(common_axial(sn, (mc[0], block), weights)[2])

    def relative(values, reference):
        return 100 * np.std(values, axis=0, ddof=1) / np.sqrt(len(values)) / reference

    return (relative(pins, pin_factor(mc[1].sum(axis=0), weights)),
            relative(profiles, common_axial(sn, mc, weights)[2]))


def intervals(sn, mc, weights):
    """Compare pins on shared axial edges with a single normalization over fuel height."""
    edges, sn_mean, mc_mean = common_axial(sn, mc, weights)
    arrays = []
    for (z, values), profile in zip((sn, mc), (sn_mean, mc_mean), strict=True):
        indices = np.abs(z[None, :] - edges[:, None]).argmin(1)
        np.testing.assert_allclose(z[indices], edges, atol=1.e-8, rtol=0)
        sums = np.add.reduceat(values, indices[:-1], axis=0)
        array = line_power(edges, sums, weights)
        np.testing.assert_allclose(np.average(array, axis=1, weights=weights), profile)
        np.testing.assert_allclose(np.average(array, axis=0, weights=np.diff(edges)),
                                   pin_factor(values.sum(axis=0), weights))
        arrays.append(array)
    return edges, *arrays


def describe(name, sn, mc, weights):
    """Report errors relative to the matched, normalized reference."""
    d = 100 * (sn / mc - 1)
    rms = np.sqrt(np.average(d**2, weights=weights))
    outside = 100 * np.average(abs(d) > 1, weights=weights)
    print(f"{name:24} {rms:9.4f} {abs(d).max():10.4f} {outside:12.4f}")


def summarize():
    print(f"{'Power distribution':24} {'RMS (%)':>9} {'Max (%)':>10} {'Over 1% (%)':>12}")
    xy, w, sn, mc_mid, std = load("mid")
    s, m = pin_factor(sn, w), pin_factor(mc_mid, w)
    a, b, count = np.array(list(assembly_factors(xy, w, s, m).values())).T
    describe("Midplane assemblies", a, b, count)
    describe("Midplane pins", s, m, w)
    positions = (core_indices(xy) + 8) // 17
    labels = ["HGFEDCBA"[i] + str(8 - j) for i, j in positions]
    d = 100 * (s / m - 1)
    reflected = np.repeat(abs(d), w)
    hot = m >= np.quantile(np.repeat(m, w), .9)

    xy, weights, sn, mc = load("assembly228")
    edges, ps, pm = intervals(sn, mc, weights)
    dz = np.diff(edges)
    describe("H8 integrated pins", pin_factor(sn[1].sum(0), weights),
             pin_factor(mc[1].sum(0), weights), weights)
    describe("H8 profile", ps @ weights, pm @ weights, dz)
    describe("H8 pin segments", ps, pm, np.outer(dz, weights))
    segment_error = abs(100 * (ps / pm - 1))
    print(f"H8 peak difference   {100 * (ps.max() / pm.max() - 1):+.4f}%")
    for name, values in (("OpenSn", ps), ("OpenMC", pm)):
        k, i = np.unravel_index(values.argmax(), values.shape)
        print(f"{name} H8 peak   pin {i}, {edges[k]:.3f} to {edges[k + 1]:.3f} cm, "
              f"power {values[k, i]:.6f}")
    print(f"H8 maximum error at or above mean power   {segment_error[pm >= 1].max():.4f}%")
    above = segment_error > 3
    if np.any(above):
        count = weights @ above.sum(axis=0)
        print(f"H8 segments above 3% error   {count}, "
              f"highest reference power {pm[above].max():.5f}")
    print(f"Midplane |error| above 1% and 2%   {(reflected > 1).sum()} and "
          f"{(reflected > 2).sum()} of {w.sum()}")
    print(f"99th percentile   {np.quantile(reflected, .99):.4f}%")
    print(f"Hottest decile   {w[hot & (abs(d) > 1)].sum()} of {w[hot].sum()} over 1%, "
          f"maximum {abs(d[hot]).max():.4f}%")
    print(f"Peak magnitude difference   {100 * (s.max() / m.max() - 1):+.4f}%")
    for solver, values in (("OpenSn", s), ("OpenMC", m)):
        i = values.argmax()
        print(f"{solver} maximum   {labels[i]} pin {i}, {values[i]:.5f}, "
              f"local difference {d[i]:+.4f}%")
    print(f"Median midplane tally standard error   {np.median(100 * std / mc_mid):.4f}%")
    _, se = sampling_errors(xy, weights, sn, mc)
    print("H8 intervals (cm)          Profile (%)   OpenMC SE (%)    Pins over 1%")
    for low, high, a, b, sigma in zip(edges[:-1], edges[1:], ps, pm, se, strict=True):
        diff = 100 * ((a @ weights) / (b @ weights) - 1)
        print(f"{low:9.4f} to {high:9.4f} {diff:14.4f} {sigma:15.4f} "
              f"{weights[abs(100 * (a / b - 1)) > 1].sum():15}")


if __name__ == "__main__":
    summarize()
