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
    """Estimated relative standard errors (%) from eight OpenMC tally blocks."""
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


def summarize():
    for case in ("mid", "assembly228"):
        xy, weights, sn, mc, *std = load(case)
        print(case, "quarter pins", len(xy), "full pins", weights.sum())
        if case == "assembly228":
            z, s, m = common_axial(sn, mc, weights)
            pin_se, axial_se = sampling_errors(xy, weights, sn, mc)
            print("Median relative pin standard error (%)", np.median(pin_se))
            print("Common axial bands", len(s), "relative standard errors (%)", axial_se)
            for a, b, x, y in zip(z, z[1:], s, m):
                print(f"{a:8.3f}–{b:8.3f} cm  {x:.5f}  {y:.5f}  {100 * (x / y - 1):+.3f}%")
            print("Axial RMS (%)", 100 * np.sqrt(np.average((s / m - 1)**2, weights=np.diff(z))))
            sn, mc = sn[1].sum(axis=0), mc[1].sum(axis=0)
        else:
            print("Median relative tally error (%)", 100 * np.median(std[0] / mc))
        s = pin_factor(sn, weights)
        m = pin_factor(mc, weights)
        if case == "mid":
            means = assembly_factors(xy, weights, s, m)
            a, b, count = np.array(list(means.values())).T
            differences = 100 * (a / b - 1)
            print("Assembly RMS (%)", np.sqrt(np.average(differences**2, weights=count)))
            for index in (a.argmax(), b.argmax(), a.argmin(), np.argmax(abs(differences))):
                print(list(means)[index], a[index], b[index], differences[index])
        delta = 100 * (s / m - 1)
        print("Peaks", s.max(), m.max(), "at", xy[s.argmax()], xy[m.argmax()])
        print("RMS (%)", np.sqrt(np.average(delta**2, weights=weights)))
        worst = np.argmax(abs(delta))
        print("Range (%)", delta.min(), delta.max(), "worst at", xy[worst], s[worst], m[worst])


if __name__ == "__main__":
    summarize()
