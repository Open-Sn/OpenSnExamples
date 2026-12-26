# SPDX-FileCopyrightText: 2026 The OpenSn Authors <https://open-sn.github.io/opensn/>
# SPDX-License-Identifier: MIT

"""Fast checks for the BEAVRS example. No solver installation required."""
import json
import math
import xml.etree.ElementTree as ET

import h5py
import numpy as np
import pytest

from compare import REFERENCES, ROOT, check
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
    mesh = f"{case}.vtu" if case.startswith("g8") else "base.vtu"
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
    ref = "g8" if case.startswith("g8") else case
    model = ET.parse(ROOT / "reference" / f"{ref}.xml")
    planes = {s.get("name"): float(s.get("coeffs"))
              for s in model.findall("geometry/surface") if s.get("type") == "z-plane"}
    fuel = 66 * math.pi * 0.39218**2 * (402.508 - 36.748)
    if case.startswith("g8"):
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
        fuel_area = np.zeros((9, 9))
        pellets = blocks[np.searchsorted(interfaces, 225.) - 1] == 11
        np.add.at(fuel_area, (y[pellets], x[pellets]), areas[pellets])
        pellet = math.pi * .39218**2 * (pins[8::-1, 8:] == 17)
        pellet[0, :] *= .5
        pellet[:, 0] *= .5
        np.testing.assert_allclose(fuel_area, pellet, rtol=1.e-8)
    else:
        height = 460.0 - planes["Top of RCCA rod lower fitting bank D"]
        expected = {10: fuel, 3: 6 * math.pi * 0.38227**2 * height}
    for block, volume in expected.items():
        assert np.diff(interfaces) @ ((blocks == block) @ areas) == pytest.approx(volume, rel=1e-8)


@pytest.mark.parametrize("case", REFERENCES)
def test_acceptance(case):
    result = json.loads((ROOT / "validation" / case / "result.json").read_text())
    delta, residual = check(result, case)
    assert abs(delta) < 50
    assert abs(residual) <= 1.e-5
    assert result["ranks"] == 4 and result["skipped"] == 0
    if case in ("assembly213", "assembly228"):
        with pytest.raises(ValueError, match="provenance"):
            check({**result, "xs_source": "1d"}, case)
        for change in [dict(grid1_subdivisions=1), dict(cells=453464), dict(coarse_cells=0)]:
            with pytest.raises(ValueError, match="spacer"):
                check({**result, **change}, case)
    ref = REFERENCES[case][0]
    for change in [dict(keff=ref + 0.00051), dict(keff=ref - 0.00051), dict(keff=math.nan),
                   dict(converged=False), dict(applied=0), dict(source_change=0.01),
                   dict(balance=dict(result["balance"], outflow_rate=1.e9)), dict(case="wrong"),
                   dict(groups=24), dict(nested=True), dict(p0=True), dict(n_polar=4),
                   dict(xs_source="full-geometry")]:
        with pytest.raises(ValueError):
            check({**result, **change}, case)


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


def test_core_power():
    from figures.power import assembly_factors, core_indices, load, pin_factor
    from pin_power import is_fuel, pin_centers

    model = ET.parse(ROOT / "reference/mid.xml")
    ids = {c.get("id") for c in model.findall("geometry/cell") if is_fuel(c.get("name", ""))}
    filters = model.findall("tallies/filter[@type='distribcell']")
    assert len(ids) == len(filters) == 56
    assert ids == {f.findtext("bins") for f in filters}
    xy, weights, sn, mc, std = load("mid")
    names = json.loads((ASSETS / "blocks.json").read_text())
    np.testing.assert_array_equal(pin_centers("mid", names), xy)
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
    from geometry import pin_centers
    np.testing.assert_array_equal(pin_centers("assembly228"), xy)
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


def test_compositions():
    def material_signature(m):
        return (m.get("temperature"), [(n.tag, n.attrib) for n in m])

    supplied = {m.get("id"): material_signature(m)
                for m in ET.parse(ASSETS / "materials.xml").findall("material")}
    for case in REFERENCES:
        xml = ET.parse(ROOT / "reference" / f"{case}.xml")
        for m in xml.findall("materials/material"):
            assert supplied[m.get("id")] == material_signature(m)


@pytest.mark.parametrize("lib,order,fuel", [
    ("h8_p1", 1, 10), ("h8_p3", 3, 10), ("g8_p2", 2, 11),
    ("g8_p3", 3, 11), ("outer_p3", 3, 12), ("baffle_70", None, None),
    ("absorber_70", None, None)])
def test_libraries(lib, order, fuel):
    fine = np.loadtxt(ASSETS / "grid600.txt")
    assert len(fine) == 601 and np.all(np.diff(fine) > 0)
    with h5py.File(ASSETS / f"{lib}.h5") as h:
        grid = h.attrs["group structure"]
        assert len(grid) == 71 and np.all(np.diff(grid) > 0)
        assert np.isin(grid, fine).all()
        with h5py.File(ASSETS / "baffle_70.h5") as other:
            np.testing.assert_array_equal(grid, other.attrs["group structure"])
        if fuel:
            for i in [fuel, 5, 7, 16]:
                assert h[f"mat{i}"].attrs["sph_order"] == order
            data = h[f"mat{fuel}/566K"]
            assert data["chi"][:].sum() == pytest.approx(1.)
            assert np.all(data["kappa-fission"][:] >= 0)
        for mat in h.values():
            d = mat["566K"]
            assert np.all(d["total"][:] >= d["absorption"][:])
            matrix = d["scatter_data/scatter_matrix"][:].reshape(70, 70, 4)
            assert np.isfinite(matrix).all() and np.all(matrix[:, :, 0] >= 0)


def test_power_accuracy():
    from figures.power import load, intervals, pin_factor, assembly_factors

    def rms(sn, mc, weights):
        return 100 * np.sqrt(np.average((sn / mc - 1)**2, weights=weights))

    xy, w, sn, mc, _ = load("mid")
    s, m = pin_factor(sn, w), pin_factor(mc, w)
    a, b, weights = np.array(list(assembly_factors(xy, w, s, m).values())).T
    assert rms(a, b, weights) < 0.5
    assert rms(s, m, w) < 1
    assert abs(s.max() / m.max() - 1) < .01
    _, w, sn, mc = load("assembly228")
    s, m = [pin_factor(data.sum(axis=0), w) for _, data in (sn, mc)]
    assert np.max(abs(s / m - 1)) < .01
    edges, ps, pm = intervals(sn, mc, w)
    assert rms(ps @ w, pm @ w, np.diff(edges)) < 1.
    assert rms(ps, pm, np.outer(np.diff(edges), w)) < 1.
    # Engineering criteria for the saved, unsmoothed ensemble of segment tallies.
    assert np.max(abs(ps / pm - 1)) < .03
    assert np.max(abs((ps @ w) / (pm @ w) - 1)) < .01
    assert abs(ps.max() / pm.max() - 1) < .01
    assert np.max(abs(ps[pm >= 1] / pm[pm >= 1] - 1)) < .01


def test_core_mapping():
    from core_data import assignments

    names = json.loads((ASSETS / "blocks.json").read_text())
    materials = json.loads((ASSETS / "core_materials.json").read_text())
    cells = ET.parse(ROOT / "reference/mid.xml").findall("geometry/cell")
    for name in names:
        assert {c.get("material") for c in cells if c.get("name") == name} == {str(materials[name])}
    for case in ("mid", "tip"):
        blocks = assignments(case)
        assert sorted(i for ids in blocks.values() for i in ids) == list(range(len(names)))
        for (library, dataset), ids in blocks.items():
            with h5py.File(ASSETS / library) as lib:
                assert dataset in lib
            for i in ids:
                tip = case == "tip" and names[i] == "RCCA bank D axial 2: Borated Water"
                if library == "baffle_70.h5" and materials[names[i]] == 16:
                    assert dataset == ("mat116" if "Baffle Water Gap" in names[i] else "mat216")
                else:
                    assert dataset == f"mat{2 if tip else materials[names[i]]}"
        assert len(blocks) == 18
        for i, lib in [(10, "h8"), (11, "g8"), (12, "outer")]:
            ids = blocks[(f"{lib}_p3.h5", f"mat{i}")]
            assert len(ids) == sum(m == i for m in materials.values())


def test_radial_inventory():
    from generate_1d import radial

    # Each fuel pin occupies one square pitch. The poison model contains
    # one loaded tube and eight fuel pins, with all areas preserved.
    for case, fuel in [("pin16", 10), ("pin24", 11), ("pin31", 12), ("poison", 11)]:
        layers, _ = radial(case)
        areas = {}
        previous = 0.
        for mid, radius in layers:
            assert radius > previous
            areas[mid] = areas.get(mid, 0.) + math.pi * (radius**2 - previous**2)
            previous = radius
        count = 8 if case == "poison" else 1
        assert sum(areas.values()) == pytest.approx(PITCH**2 * (9 if count == 8 else 1), rel=1e-12)
        assert areas[fuel] == pytest.approx(count * math.pi * .39218**2, rel=1e-12)
        if case == "poison":
            assert areas[15] == pytest.approx(math.pi * (.42672**2 - .2413**2), rel=1e-12)


def test_axial_composition():
    from generate_1d import axial_layers

    # Independently integrate the H8 mesh to check all axial-slab fractions.
    part = ET.parse(ASSETS / "base.vtu")
    points = np.fromstring(part.findtext(".//Points/DataArray"), sep=" ").reshape(-1, 3)

    def integers(field):
        return np.fromstring(part.findtext(f".//DataArray[@Name='{field}']"), sep=" ", dtype=int)

    ids = integers("BlockID")
    coordinates = points[integers("connectivity"), :2]
    areas = np.zeros(len(ids))
    for index, polygon in zip(ids, np.split(coordinates, integers("offsets")[:-1]), strict=True):
        x, y = polygon.T
        areas[index] = (x @ np.roll(y, -1) - y @ np.roll(x, -1)) / 2
    _, edges, blocks = assembly_layers("assembly228")
    intervals = json.loads((ASSETS / "axial.json").read_text())
    materials, heights = np.array(axial_layers()).T
    thickness = np.diff(heights, prepend=0.)
    assert np.all(thickness > 0)
    np.testing.assert_array_equal(heights[-1], edges[-1])
    for row, layer, lo, hi in zip(intervals, blocks, edges[:-1], edges[1:], strict=True):
        np.testing.assert_allclose(row["z_cm"], [lo, hi], rtol=0, atol=1.e-10)
        fractions = row["material_volume_fractions"]
        assert set(map(int, fractions)) == set(layer)
        for mid, expected in fractions.items():
            value = areas[layer == int(mid)].sum() / areas.sum()
            assert value == pytest.approx(expected, abs=1.e-8)
            selected = (heights > lo) & (heights <= hi) & (materials == int(mid))
            assert thickness[selected].sum() / (hi - lo) == pytest.approx(value, abs=1.e-8)


@pytest.mark.parametrize("case", ["mid", "assembly228"])
def test_power_models(tmp_path, monkeypatch, case):
    from pool_power import RUNS, prepare

    monkeypatch.chdir(tmp_path)
    prepare(case)
    original = ET.parse(ROOT / "reference" / f"{case}.xml")
    for run in RUNS[case]:
        model = ET.parse(str(run[0]) + "/model.xml")
        for tag in ["materials", "geometry", "tallies"]:
            assert ET.tostring(model.find(tag)) == ET.tostring(original.find(tag))
        fields = ["seed", "particles", "inactive", "batches"]
        assert tuple(int(model.findtext("settings/" + f)) for f in fields) == run
        assert len(model.findall("settings/source")) == 1
        if case == "assembly228":
            checkpoints = model.findtext("settings/state_point/batches")
            assert list(map(int, checkpoints.split())) == list(range(run[2], run[3] + 1, 250))


def test_midplane_pooling():
    from pool_power import midplane

    first = dict(xy=np.array([[0., 1.]]), images=np.array([2]),
                 power=np.array([2.]), std=np.array([.2]))
    second = dict(first, power=np.array([9.]))
    combined = midplane(first, second)
    assert combined["power"][0] == pytest.approx(53. / 9.)
    assert combined["std"][0] == pytest.approx(.2 * math.sqrt(41.) / 9.)
    with pytest.raises(AssertionError):
        midplane(first, dict(second, images=np.array([4])))


def test_h8_pooling():
    from pool_power import assembly

    with np.load(ROOT / "reference/assembly228_power.npz") as data:
        runs = [dict(z=data["z"], blocks=a, power=a.mean(axis=0))
                for a in np.split(data["blocks"], [8, 16, 24, 32, 48, 64])]
        pooled = assembly(*runs)
        np.testing.assert_allclose(pooled["power"], data["power"], rtol=1.e-12)
        np.testing.assert_array_equal(pooled["block_seed"], data["block_seed"])
        # An independent history-weighted sum must give the same result as block pooling.
        expected = np.average([r["power"] for r in runs], axis=0, weights=[1, 1, 1, 1, 2, 2, 2])
        np.testing.assert_allclose(expected, data["power"], rtol=1.e-12)
        with pytest.raises(ValueError, match="Incomplete"):
            assembly(*runs[:-1])
        with pytest.raises(ValueError, match="blocks"):
            assembly(*runs[:-1], runs[0])
        runs[1]["z"] = runs[1]["z"] + .01
        with pytest.raises(AssertionError):
            assembly(*runs)


def test_absorber_cell():
    """Check the local control rod and all eight pin stacks against H8."""
    openmc = pytest.importorskip("openmc")
    from generate_1d import absorber

    model, selected = absorber()
    assert [m.id for m in selected] == [3]
    faces = list(model.geometry.get_all_surfaces().values())
    planes = [s for s in faces if isinstance(s, openmc.Plane)]
    assert len(planes) == 6 and all(s.boundary_type == "reflective" for s in planes)
    xml = ET.parse(ROOT / "reference/assembly228.xml")
    pitch = float(xml.findtext("geometry/lattice/pitch").split()[0])
    radii = {s.get("name"): float(s.get("coeffs").split()[-1])
             for s in xml.findall("geometry/surface[@type='z-cylinder']")}
    for x in (-pitch, 0., pitch):
        for y in (-pitch, 0., pitch):
            if x or y:
                layers = ["Fuel pellet OR", "Fuel clad IR", "Fuel clad OR"]
                materials = [10, 5, 7, 16]
            else:
                layers = ["RCCA rod AIC OR", "RCCA rod clad IR", "RCCA rod clad OR",
                          "Guide tube IR", "Guide tube OR"]
                materials = [3, 5, 2, 16, 7, 16]
            edges = [0., *(radii[k] for k in layers), pitch / 2]
            actual = sorted(s.r for s in faces if isinstance(s, openmc.ZCylinder)
                            and s.x0 == x and s.y0 == y)
            np.testing.assert_allclose(actual, edges[1:-1], atol=1.e-12, rtol=0)
            for a, b, mid in zip(edges[:-1], edges[1:], materials, strict=True):
                point = (x + (a + b) / 2, y, 0.)
                assert model.geometry.find(point)[-1].fill.id == mid


def test_assembly_libraries():
    from geometry import assembly_library

    for case in ("assembly213", "assembly228", "g8"):
        _, _, blocks = assembly_layers(case)
        for material in np.unique(blocks):
            lib = assembly_library(case, material)
            with h5py.File(ASSETS / lib) as h:
                assert f"mat{material}" in h
            if material == 3:
                assert lib == "absorber_70.h5"
            else:
                assert lib == ("g8_p2.h5" if case == "g8" else "h8_p1.h5")


def test_h8_diagonal_check():
    from figures.ends import leave_one_out, saved
    from figures.power import load

    weights, data = saved()
    assert len(leave_one_out()) == 7
    pairs = data["pairs"]
    xy, _, _, _ = load("assembly228")
    np.testing.assert_array_equal(xy[pairs], xy[:, ::-1])
    np.testing.assert_array_equal(pairs[pairs], np.arange(len(xy)))
    assert (pairs == np.arange(len(xy))).sum() > 0
    # The main error and counts must retain every unsmoothed quarter pin.
    s, m = data["sn"], data["mc"]
    assert s.shape == m.shape == (19, 72) and weights.sum() == 264
    np.testing.assert_allclose(data["error"], 100 * (s / m - 1))
    np.testing.assert_allclose(data["profile"], 100 * ((s @ weights) / (m @ weights) - 1))
    np.testing.assert_allclose(data["diagonal"], 100 * (2 * s / (m + m[:, pairs]) - 1))
    assert np.isfinite(data["se"]).all() and np.all(data["se"] > 0)
    np.testing.assert_allclose(s, s[:, pairs], atol=0, rtol=1.e-5)
    np.testing.assert_allclose((1 + data["profile"][:, None] / 100)
                               * (1 + data["local"] / 100), s / m, atol=1.e-14, rtol=0)


@pytest.mark.parametrize("case", ["assembly228", "assembly213", "g8"])
def test_transport_edges(case):
    from geometry import transport_edges

    edges, _, _ = assembly_layers(case)
    original = edges.copy()
    fine = transport_edges(case, edges)
    np.testing.assert_array_equal(edges, original)
    if case == "g8":
        np.testing.assert_array_equal(fine, original)
        return
    planes = {p.get("name"): float(p.get("coeffs"))
              for p in ET.parse(ROOT / "reference" / f"{case}.xml").findall("geometry/surface")
              if p.get("type") == "z-plane"}
    a, b = planes["Bottom of grid 1"], planes["GT Dashpot plane"]
    assert len(fine) == 91 and set(original).issubset(fine) and min(np.diff(fine)) > 0
    near = [z for z in fine if a - 1.e-8 <= z <= b + 1.e-8]
    np.testing.assert_allclose(near, [a, (2 * a + b) / 3, (a + 2 * b) / 3, b], atol=1.e-10, rtol=0)
    assert 81 * sum(h > .1 for h in np.diff(original)) == (7047 if case == "assembly228" else 7128)
    with pytest.raises(ValueError, match="interfaces"):
        transport_edges(case, fine)
