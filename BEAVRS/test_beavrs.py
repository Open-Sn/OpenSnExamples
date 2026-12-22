# SPDX-FileCopyrightText: 2026 The OpenSn Authors <https://open-sn.github.io/opensn/>
# SPDX-License-Identifier: MIT

"""Fast checks for the BEAVRS example. No solver installation required."""
import json
import math
import xml.etree.ElementTree as ET

import h5py
import numpy as np
import pytest

from compare import AccuracyError, REFERENCES, ROOT, check
from geometry import ASSETS, G8_CASES, PITCH, assembly_layers, core_edges


def test_slices():
    for name, low, high in [("mid", 220, 230), ("tip", 377, 378)]:
        model = ET.parse(ROOT / "reference" / f"{name}.xml")
        planes = {s.get("name"): float(s.get("coeffs"))
                  for s in model.findall("geometry/surface") if s.get("type") == "z-plane"}
        assert (planes["Lowest Extent"], planes["Highest Extent"]) == (low, high)
        if name == "tip":
            assert planes["Bottom of RCCA rod bank D"] < low
            assert high < planes["Top of RCCA rod lower fitting bank D"]
        else:
            assert high < planes["Bottom of RCCA rod bank D"]
    edges = core_edges()
    assert edges[0] == 0 and edges[-1] > 213.6561 and min(np.diff(edges)) > 0


@pytest.mark.parametrize("case", ["assembly213", "assembly228", *G8_CASES])
def test_assembly_inventory(case):
    # Integrate labeled prisms independently of the transport mesh reader.
    mesh = f"{case}.vtu" if case in G8_CASES else "base.vtu"
    piece = ET.parse(ASSETS / mesh).find("./UnstructuredGrid/Piece")

    def read(path, dtype=int):
        return np.fromstring(piece.find(path).text, sep=" ", dtype=dtype)

    points = read("Points/DataArray", float).reshape(-1, 3)
    ids = read("CellData/DataArray[@Name='BlockID']")
    vertices = points[read("Cells/DataArray[@Name='connectivity']"), :2]
    ends = read("Cells/DataArray[@Name='offsets']")
    areas = np.zeros(len(ids))
    centers = np.zeros((len(ids), 2))
    for column, polygon in zip(ids, np.split(vertices, ends[:-1])):
        centers[column] = polygon.mean(axis=0)
        x, y = polygon.T
        areas[column] = (x @ np.roll(y, -1) - y @ np.roll(x, -1)) / 2
    assert np.all(areas > 0)
    assert areas.sum() == pytest.approx(10.75182**2, rel=1e-8)
    z, interfaces, blocks = assembly_layers(case)
    assert set(interfaces) <= set(z)
    assert 0 < min(np.diff(z)) and max(np.diff(z)) <= 6 + 1.e-12
    ref = "g8" if case in G8_CASES else case
    model = ET.parse(ROOT / "reference" / f"{ref}.xml")
    planes = {s.get("name"): float(s.get("coeffs"))
              for s in model.findall("geometry/surface") if s.get("type") == "z-plane"}
    fuel = 66 * math.pi * 0.39218**2 * (402.508 - 36.748)
    if case in G8_CASES:
        height = (planes["Top of active poison in BPRA rod"]
                  - planes["Top of lower fitting in BPRA rod"])
        annulus = math.pi * (0.42672**2 - 0.24130**2)
        expected = {11: fuel, 15: 4 * annulus * height}
        # Compare every poison pin with the original full OpenMC lattice.
        pins = np.fromstring(model.findtext("geometry/lattice/universes"), sep=" ",
                             dtype=int).reshape(17, 17)
        assert model.find("materials/material[@id='11']").get("name") == "Fuel 2.4%"
        assert model.find("materials/material[@id='15']").get("name") == "Borosilicate Glass"
        assert (pins == 17).sum() == 264
        assert (pins == 37).sum() == 16
        np.testing.assert_array_equal(pins, pins[::-1])
        np.testing.assert_array_equal(pins, pins[:, ::-1])
        x, y = np.rint(centers.T / PITCH).astype(int)
        glass = blocks[np.searchsorted(interfaces, 225.) - 1] == 15
        actual = np.zeros((9, 9))
        np.add.at(actual, (y[glass], x[glass]), areas[glass])
        reference = annulus * (pins[8::-1, 8:] == 37)
        reference[0, :] *= 0.5
        reference[:, 0] *= 0.5
        np.testing.assert_allclose(actual, reference, rtol=1e-8)
    else:
        height = 460.0 - planes["Top of RCCA rod lower fitting bank D"]
        expected = {10: fuel, 3: 6 * math.pi * 0.38227**2 * height}
    for block, volume in expected.items():
        assert np.diff(interfaces) @ ((blocks == block) @ areas) == pytest.approx(volume, rel=1e-8)


@pytest.mark.parametrize("prefix", ["h8", "g8"])
def test_group_refinement(prefix):
    # Check nested energies and reaction rates with the supplied training spectra.
    fine, spectra, coarse = {"h8": ("assembly361.h5", "spectra.npz", "assembly.h5"),
                             "g8": ("g8_361.h5", "g8_spectra.npz", "g8_24.h5")}[prefix]
    with (h5py.File(ASSETS / fine) as src, np.load(ASSETS / spectra) as flux,
          h5py.File(ASSETS / coarse) as few, h5py.File(ASSETS / f"{prefix}_70.h5") as many,
          h5py.File(ASSETS / f"{prefix}_nested70.h5") as nested,
          h5py.File(ASSETS / "core.h5") as core):
        assert set(src) == set(few) == set(many) == set(nested) == set(flux)
        energies = src.attrs["group structure"]
        assert set(few.attrs["group structure"]) < set(nested.attrs["group structure"])
        distances = abs(core.attrs["group structure"][:, None] - energies)
        np.testing.assert_array_equal(many.attrs["group structure"],
                                      energies[np.argmin(distances, axis=1)])
        for lib, n in [(few, 24), (many, 70), (nested, 70)]:
            edges = lib.attrs["group structure"]
            assert len(edges) == n + 1 and np.all(np.diff(edges) > 0)
            assert set(edges) < set(energies)
            for name in lib:
                weights, _ = np.histogram(energies[:-1], bins=edges, weights=flux[name][::-1])
                for reaction in ["total", "absorption", "nu-fission"]:
                    if reaction in src[name]["566K"]:
                        rate = flux[name] @ src[name]["566K"][reaction][:]
                        grouped = weights[::-1] @ lib[name]["566K"][reaction][:]
                        assert grouped == pytest.approx(rate, rel=1.e-11, abs=1.e-15)


@pytest.mark.parametrize("case", REFERENCES)
def test_acceptance(case):
    balance = dict(production_rate=1., absorption_rate=0.99, inflow_rate=0., outflow_rate=0.01)
    ref = REFERENCES[case][0]
    good = dict(case=case, groups=70, keff=ref - 0.001, converged=True, source_change=1.e-8,
                nested=False, applied=5, iterations=6, balance=balance)
    assert check(good, case)[0] == pytest.approx(-100.)
    for change in [dict(keff=ref + 0.00201), dict(keff=ref - 0.00201), dict(keff=math.nan),
                   dict(converged=False), dict(applied=0), dict(source_change=0.01),
                   dict(balance=dict(balance, outflow_rate=0.011)), dict(case="wrong"),
                   dict(groups=24), dict(nested=True)]:
        with pytest.raises(ValueError):
            check({**good, **change}, case)


@pytest.mark.parametrize("case,groups", [
    ("mid", 70), ("tip", 70), ("assembly213", 70), ("assembly228", 70), ("g8", 70),
    ("assembly213", 24), ("assembly228", 24), ("g8", 24),
])
def test_packaged_results(case, groups):
    folder = "validation" if groups == 70 else "validation24"
    result = json.loads((ROOT / folder / case / "result.json").read_text())
    check(result, case, groups)


@pytest.mark.parametrize("case", ["assembly228", "assembly213", "g8_p1"])
def test_nested_grid_misses_target(case):
    result = json.loads((ROOT / "sensitivity" / case / "result.json").read_text())
    with pytest.raises(AccuracyError):
        check(result, case, nested=True)
    with pytest.raises(ValueError, match="energy grid"):
        check(result, case)


@pytest.mark.parametrize("groups", [24, 70])
def test_g8_p1_misses_target(groups):
    path = ROOT / "sensitivity" / str(groups) / "g8_p1" / "result.json"
    with pytest.raises(AccuracyError):
        check(json.loads(path.read_text()), "g8_p1", groups)


@pytest.mark.parametrize("case", REFERENCES)
def test_histories(case):
    history = np.genfromtxt(ROOT / "figures/iterations.csv", delimiter=",", names=True,
                            encoding="utf8", dtype=None)
    entries = history[history["case"] == case]
    summary = json.loads((ROOT / "validation" / case / "result.json").read_text())
    assert np.all(np.diff(entries["iteration"]) > 0)
    final = entries[-1]
    assert final["iteration"] == summary["iterations"]
    # The log prints k to seven decimal places and the change to six significant digits.
    assert final["keff"] == pytest.approx(summary["keff"], abs=5.1e-8)
    assert final["source_change"] == pytest.approx(summary["source_change"], rel=5.1e-6, abs=0)


@pytest.mark.parametrize("case", ["mid", "assembly228"])
def test_power_run(case):
    folder = ROOT / "validation" / case
    power_run = json.loads((folder / "power_run.json").read_text())
    check(power_run, case)
    baseline = json.loads((folder / "result.json").read_text())
    assert power_run["cells"] == baseline["cells"]
    assert power_run["coarse_cells"] == baseline["coarse_cells"]
    # Compare repeated runs at the solver's eigenvalue stopping tolerance.
    assert power_run["keff"] == pytest.approx(baseline["keff"], rel=1.e-6, abs=0)


def test_core_power():
    from figures.power import assembly_factors, core_indices, load, pin_factor
    from pin_power import is_fuel

    model = ET.parse(ROOT / "reference/mid.xml")
    ids = {c.get("id") for c in model.findall("geometry/cell") if is_fuel(c.get("name", ""))}
    filters = model.findall("tallies/filter[@type='distribcell']")
    assert len(ids) == len(filters) == 56
    assert ids == {f.findtext("bins") for f in filters}
    xy, weights, sn, mc, std = load("mid")
    ij = core_indices(xy)
    assert np.all((0 <= ij) & (ij < 128))
    assert len(np.unique(ij, axis=0)) == 12828
    assert np.all(std > 0) and np.all(mc > 0)
    assert sn.shape == mc.shape == std.shape == (12828,)
    s, m = pin_factor(sn, weights), pin_factor(mc, weights)
    means = assembly_factors(xy, weights, s, m)
    a, b, counts = np.array(list(means.values())).T
    assert len(means) == 56 and counts.sum() == 193
    for values in (a, b):
        assert np.average(values, weights=counts) == pytest.approx(1., abs=1.e-12)


def test_h8_power():
    from figures.power import common_axial, line_power, load, sampling_errors

    model = ET.parse(ROOT / "reference/assembly228.xml")
    lattice = np.fromstring(model.findtext("geometry/lattice/universes"), sep=" ").reshape(17, 17)
    xy, weights, sn, mc = load("assembly228")
    expected = np.argwhere(lattice[8::-1, 8:] == 15)[:, ::-1]
    np.testing.assert_allclose(xy, expected * PITCH, atol=1.e-10, rtol=0)
    assert len(xy) == 72 and weights.sum() == 264
    assert sn[1].shape == (66, 72) and mc[1].shape == (45, 72)
    edges, s, m = common_axial(sn, mc, weights)
    assert len(edges) == 20 and np.all(np.diff(edges) > 0)
    for (z, values), profile in zip((sn, mc), (s, m)):
        assert np.all(values > 0)
        assert np.ptp(z) == pytest.approx(365.76, abs=1.e-10)
        # Integrate the normalized profiles on each original grid and the common one.
        linear = line_power(z, values, weights)
        mean = np.average(linear, weights=weights, axis=1)
        assert np.average(mean, weights=np.diff(z)) == pytest.approx(1., abs=1.e-12)
        integral = np.r_[0., np.cumsum(mean * np.diff(z))]
        np.testing.assert_allclose(np.diff(np.interp(edges, z, integral)),
                                   profile * np.diff(edges), atol=1.e-11, rtol=0)
    for errors in sampling_errors(xy, weights, sn, mc):
        assert np.all(np.isfinite(errors)) and np.all(errors > 0)
