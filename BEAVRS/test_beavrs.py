# SPDX-FileCopyrightText: 2026 The OpenSn Authors <https://open-sn.github.io/opensn/>
# SPDX-License-Identifier: MIT

"""Fast checks for the BEAVRS example. No solver installation required."""
from contextlib import ExitStack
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


@pytest.mark.parametrize("case", ["assembly213", "assembly228", *G8_CASES, "g8_16", "g8_fine"])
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
    z, interfaces, blocks = assembly_layers("g8" if case in ("g8_16", "g8_fine") else case)
    if case in ("g8_16", "g8_fine"):
        with np.load(ASSETS / f"{case}_map.npz") as data:
            np.testing.assert_array_equal(interfaces, data["axial_edges_cm"])
            blocks = data["block_ids"]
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


@pytest.mark.parametrize("prefix", ["h8", "g8", "outer"])
def test_group_refinement(prefix):
    # Check nested energies and reaction rates with the supplied training spectra.
    fine, spectra, coarse = {"h8": ("assembly361.h5", "spectra.npz", "assembly.h5"),
                             "g8": ("g8_361.h5", "g8_spectra.npz", "g8_24.h5"),
                             "outer": ("outer_361.h5", "outer_spectra.npz", None)}[prefix]
    with (h5py.File(ASSETS / fine) as src, np.load(ASSETS / spectra) as flux,
          h5py.File(ASSETS / f"{prefix}_70.h5") as many, ExitStack() as stack):
        assert set(src) == set(many) == set(flux)
        energies = src.attrs["group structure"]
        distances = abs(np.loadtxt(ASSETS / "casmo70.txt")[:, None] - energies)
        np.testing.assert_array_equal(many.attrs["group structure"],
                                      energies[np.argmin(distances, axis=1)])
        bands = [(many, 70)]
        if coarse:
            few = stack.enter_context(h5py.File(ASSETS / coarse))
            nested = stack.enter_context(h5py.File(ASSETS / f"{prefix}_nested70.h5"))
            assert set(few) == set(nested) == set(src)
            assert set(few.attrs["group structure"]) < set(nested.attrs["group structure"])
            bands.extend([(few, 24), (nested, 70)])
        for lib, n in bands:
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
    good = dict(case=case, xs_source="1d", groups=70, keff=ref - 0.001, converged=True,
                source_change=1.e-8, nested=False, applied=5, iterations=6, balance=balance)
    assert check(good, case)[0] == pytest.approx(-100.)
    if case in ("mid", "tip", "g8"):
        with pytest.raises(ValueError, match="provenance"):
            check(dict(good, xs_source="full-geometry"), case)
    for change in [dict(keff=ref + 0.00201), dict(keff=ref - 0.00201), dict(keff=math.nan),
                   dict(converged=False), dict(applied=0), dict(source_change=0.01),
                   dict(balance=dict(balance, outflow_rate=0.011)), dict(case="wrong"),
                   dict(groups=24), dict(nested=True), dict(p0=True)]:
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
    assert power_run != baseline
    assert power_run["cells"] == baseline["cells"]
    assert power_run["coarse_cells"] == baseline["coarse_cells"]
    # Compare repeated runs at the solver's eigenvalue stopping tolerance.
    assert power_run["keff"] == pytest.approx(baseline["keff"], rel=1.e-6, abs=0)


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


def test_source_models():
    from assemble_xs import G8, H8, OUTER

    for name, selection in [("assembly361", H8), ("g8_361", G8), ("outer_361", OUTER)]:
        expected = {f"mat{i}": model for model, ids in selection.items() for i in ids}
        with h5py.File(ASSETS / f"{name}.h5") as library:
            assert set(library) == set(expected)
            for material, model in expected.items():
                # Only the original H8 library predates the environment attribute.
                attrs = library[material].attrs
                if name != "assembly361" or "environment" in attrs:
                    assert attrs["environment"] == model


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
                assert dataset == f"mat{2 if tip else materials[names[i]]}"
        assert len(blocks) == 16
        for i, lib in [(10, "h8"), (11, "g8"), (12, "outer")]:
            ids = blocks[(f"{lib}_70.h5", f"mat{i}")]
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


def test_transport_correction():
    # The paired P0 models preserve total minus within-group scatter exactly.
    with (h5py.File(ASSETS / "h8_70.h5") as parent, h5py.File(ASSETS / "h8_p0.h5") as p0):
        assert set(parent) == set(p0)
        for mat in parent:
            assert p0[mat].attrs["order"] == 0
            base = parent[mat]["566K"]
            xs = p0[mat]["566K"]
            original = base["scatter_data/scatter_matrix"][:].reshape(70, 70, 4)
            transfer = xs["scatter_data/scatter_matrix"][:].reshape(70, 70)
            weight = xs["scatter_data/multiplicity_matrix"][:].reshape(70, 70)
            np.testing.assert_allclose(np.diag(base["total"][:]) - original[:, :, 0],
                                       np.diag(xs["total"][:]) - transfer, atol=1.e-13, rtol=0)
            assert np.all(transfer >= 0)
            assert np.all(weight > 0)
            np.testing.assert_allclose((transfer / weight).sum(1) + xs["absorption"][:],
                                       xs["total"][:], rtol=1.e-13)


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


def test_p0_diagnostic():
    from compare import check_transport
    folder = ROOT / "diagnostics/p0"
    result = json.loads((folder / "result.json").read_text())
    check_transport(result, "assembly228", p0=True)
    with pytest.raises(ValueError, match="Wrong scattering"):
        check(result, "assembly228")
    mc = json.loads((folder / "openmc.json").read_text())
    assert (mc["case"], mc["groups"], mc["order"]) == ("assembly228", 70, 0)
    assert 0 < mc["keff"] < math.inf and 0 < mc["std_dev"] < math.inf
    assert abs(result["keff"] - mc["keff"]) * 1.e5 <= 200
    assert abs(result["keff"] - REFERENCES["assembly228"][0]) * 1.e5 <= 200


@pytest.mark.parametrize("case", ["g8_slice8", "g8_slice16", "g8_slice_fine"])
def test_slice_diagnostics(case):
    from compare import check_transport
    result = json.loads((ROOT / "diagnostics" / case / "result.json").read_text())
    check_transport(result, case)
    base = {"g8_slice8": "g8", "g8_slice16": "g8_16", "g8_slice_fine": "g8_fine"}[case]
    part = ET.parse(ASSETS / f"{base}.vtu").find(".//Piece")
    assert result["cells"] == int(part.get("NumberOfCells"))
    assert result["coarse_cells"] == 81
    ref = json.loads((ROOT / "diagnostics/g8_slice_openmc.json").read_text())
    model = ET.parse(ROOT / "reference/g8_slice.xml")
    for setting in ("particles", "batches", "inactive", "seed"):
        assert int(model.findtext(f"settings/{setting}")) == ref[setting]
    assert 0 < ref["std_dev"] < math.inf
    assert abs(result["keff"] - ref["keff"]) * 1.e5 <= 200
