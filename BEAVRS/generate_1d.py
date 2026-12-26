# SPDX-FileCopyrightText: 2026 The OpenSn Authors <https://open-sn.github.io/opensn/>
# SPDX-License-Identifier: MIT

"""Calculate fine-group material data in local OpenMC cells and slabs."""
import argparse
import json
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parent
PITCH = 1.25984
FUEL = .39218
SEEDS = {"pin16": 63010003, "pin24": 63010011, "pin31": 63010012,
         "poison": 63010015, "vessel": 63010008, "axial": 63020001,
         "baffle": 63010008, "absorber": 63020001}


def radial(case):
    radius = PITCH / np.sqrt(np.pi)
    if case.startswith("pin"):
        fuel = {"pin16": 10, "pin24": 11, "pin31": 12}[case]
        return [(fuel, FUEL), (5, .40005), (7, .4572), (16, radius)], [fuel, 5, 7, 16]
    if case == "poison":
        layers = [(1, .214), (2, .23051), (5, .24130), (15, .42672),
                  (5, .43688), (2, .48387), (16, .56134), (7, .60198)]
        # Eight neighbouring fuel sites form a driver annulus. Preserve the
        # area of fuel, gap and clad and split the water on either side.
        start = radius**2 + 4 * (radius**2 - .4572**2)
        layers.append((16, np.sqrt(start)))
        for material, r in [(11, FUEL), (5, .40005), (7, .4572)]:
            layers.append((material, np.sqrt(start + 8 * r**2)))
        layers.append((16, 3 * radius))
        return layers, [1, 2, 15]
    raise ValueError(f"Unknown radial environment {case}")


def axial_layers():
    """Preserve inventory by stacking symmetric material layers at each elevation."""
    intervals = json.loads((ROOT / "assets/axial.json").read_text())
    layers = []
    for interval in intervals:
        lo, hi = interval["z_cm"]
        fractions = {int(i): f for i, f in interval["material_volume_fractions"].items()}
        np.testing.assert_allclose(sum(fractions.values()), 1., atol=1.e-12, rtol=0)
        others = [(i, fractions[i] / 2) for i in sorted(fractions) if i != 10]
        center = [(10, fractions[10])] if 10 in fractions else []
        period = others + center + others[::-1]
        z = lo
        for repeat in range(8):
            for i, fraction in period[:-1]:
                z += (hi - lo) / 8 * fraction
                layers.append((i, z))
            z = lo + (hi - lo) * (repeat + 1) / 8
            layers.append((period[-1][0], z))
    return layers


def slab(case):
    if case == "vessel":
        # Fuel and moderator drive a steel-water interface, with a carbon steel sample.
        return [(12, .45), (16, 1.1), (2, 1.6), (16, 2.1), (8, 2.6)], [2, 8, 16]
    return axial_layers(), [2, 3, 6, 17, 18]


def model_1d(case):
    import openmc

    materials = {m.id: m for m in openmc.Materials.from_xml(ROOT / "assets/materials.xml")}
    cylinder = case not in ("vessel", "axial")
    layers, selected = radial(case) if cylinder else slab(case)
    extent = layers[-1][1]
    if cylinder:
        z0 = openmc.ZPlane(z0=-.5, boundary_type="reflective")
        z1 = openmc.ZPlane(z0=.5, boundary_type="reflective")
        region = +z0 & -z1
        low, high = [-extent, -extent, -.5], [extent, extent, .5]
        boundary = "white"
    else:
        boundary = "vacuum" if case == "axial" else "reflective"
        region = +openmc.ZPlane(z0=0., boundary_type=boundary)
        for plane in (openmc.XPlane, openmc.YPlane):
            region &= +plane(-.5, boundary_type="reflective")
            region &= -plane(.5, boundary_type="reflective")
        low, high = [-.5, -.5, 0.], [.5, .5, extent]
    cells = []
    previous = None
    for material, upper in layers:
        bc = boundary if upper == extent else "transmission"
        face = (openmc.ZCylinder(r=upper, boundary_type=bc) if cylinder
                else openmc.ZPlane(z0=upper, boundary_type=bc))
        bounds = region & -face
        if previous is not None:
            bounds &= +previous
        cells.append(openmc.Cell(fill=materials[material], region=bounds))
        previous = face
    model = openmc.Model(geometry=openmc.Geometry(cells))
    if case == "pin16":
        low, high = [-FUEL, -FUEL, -.5], [FUEL, FUEL, .5]
    elif case == "axial":
        low[2], high[2] = 36.748, 402.508
    model.materials = openmc.Materials([materials[i] for i in sorted({i for i, _ in layers})])
    settings = model.settings
    settings.source = openmc.IndependentSource(space=openmc.stats.Box(low, high),
                                               constraints={"fissionable": True})
    settings.temperature = {"method": "interpolation"}
    settings.seed = SEEDS[case]
    settings.particles = 20000
    settings.inactive = 200
    settings.batches = 2200
    if case.startswith("pin"):
        settings.output = {"tallies": False}
    return model, [materials[i] for i in selected]


def baffle():
    """Six fuel periods followed by the water gap, baffle and reflector."""
    import openmc

    m = {mat.id: mat for mat in openmc.Materials.from_xml((ROOT / "assets") / "materials.xml")}
    for new in [116, 216]:
        a = m[16].clone()
        a.id = new
        m[new] = a
    p = PITCH
    r0, r1, r2 = FUEL, 0.40005, 0.4572
    fu, gap, cl = np.diff(np.pi * np.array([0.0, r0, r1, r2]) ** 2 / p)
    w = p - (fu + gap + cl)
    pitch = [
        (16, w / 2),
        (7, cl / 2),
        (5, gap / 2),
        (12, fu),
        (5, gap / 2),
        (7, cl / 2),
        (16, w / 2),
    ]
    # Preserve the water at the assembly edge plus the separate baffle gap.
    pad = (21.50364 - 17 * p) / 2
    layers = pitch * 6 + [(116, pad + 0.1627), (2, 2.2225), (216, 16.73324)]
    cells = []
    low = openmc.ZPlane(z0=0.0, boundary_type="reflective")
    box = +openmc.XPlane(x0=-0.5, boundary_type="reflective") & -openmc.XPlane(
        x0=0.5, boundary_type="reflective"
    )
    box &= +openmc.YPlane(y0=-0.5, boundary_type="reflective") & -openmc.YPlane(
        y0=0.5, boundary_type="reflective"
    )
    z = 0.0
    for i, (mid, width) in enumerate(layers):
        z += width
        top = openmc.ZPlane(
            z0=z, boundary_type="vacuum" if i == len(layers) - 1 else "transmission"
        )
        cells.append(openmc.Cell(fill=m[mid], region=box & +low & -top))
        low = top
    model = openmc.Model(geometry=openmc.Geometry(cells))
    model.materials = openmc.Materials([m[i] for i in sorted(set(k for k, d in layers))])
    s = model.settings
    s.source = openmc.IndependentSource(
        space=openmc.stats.Box([-0.5, -0.5, 0], [0.5, 0.5, 6 * p]),
        constraints={"fissionable": True},
    )
    s.temperature = {"method": "interpolation"}
    s.seed = SEEDS["baffle"]
    s.particles = 20000
    s.inactive = 200
    s.batches = 2200
    s.output = {"tallies": False}
    return model, [m[i] for i in [2, 116, 216]]


def absorber():
    """A reflected 3 × 3 lattice with the bank D control rod in its center."""
    import openmc

    mats = {m.id: m for m in openmc.Materials.from_xml(ROOT / "assets/materials.xml")}
    half = 1.5 * PITCH
    box = +openmc.ZPlane(z0=-.5, boundary_type="reflective")
    box &= -openmc.ZPlane(z0=.5, boundary_type="reflective")
    for plane in (openmc.XPlane, openmc.YPlane):
        box &= +plane(-half, boundary_type="reflective")
        box &= -plane(half, boundary_type="reflective")
    cells = []
    water = box
    for x in (-PITCH, 0, PITCH):
        for y in (-PITCH, 0, PITCH):
            if x or y:
                layers = [(10, FUEL), (5, .40005), (7, .4572)]
            else:
                layers = [(3, .38227), (5, .38608), (2, .48387), (16, .56134), (7, .60198)]
            region = box
            for mid, radius in layers:
                face = openmc.ZCylinder(x0=x, y0=y, r=radius)
                cells.append(openmc.Cell(fill=mats[mid], region=region & -face))
                region &= +face
            water &= +face
    cells.append(openmc.Cell(fill=mats[16], region=water))
    model = openmc.Model(geometry=openmc.Geometry(cells))
    model.materials = openmc.Materials([mats[i] for i in (2, 3, 5, 7, 10, 16)])
    settings = model.settings
    space = openmc.stats.Box([-half, -half, -.5], [half, half, .5])
    settings.source = openmc.IndependentSource(space=space, constraints={"fissionable": True})
    settings.temperature = {"method": "interpolation"}
    settings.seed = SEEDS["absorber"]
    settings.particles = 20000
    settings.inactive = 200
    settings.batches = 2200
    settings.output = {"tallies": False}
    return model, [mats[3]]


def library(model, materials, edges=None):
    import openmc
    import openmc.mgxs as mgxs

    lib = mgxs.Library(model.geometry)
    lib.energy_groups = mgxs.EnergyGroups(
        mgxs.GROUP_STRUCTURES["SHEM-361"] if edges is None else edges
    )
    lib.domain_type = "material"
    lib.domains = materials
    lib.by_nuclide = False
    lib.scatter_format = "legendre"
    lib.correction = None
    lib.legendre_order = 3
    lib.mgxs_types = ["total", "absorption", "nu-fission", "fission", "chi",
                      "nu-scatter matrix", "multiplicity matrix", "kappa-fission"]
    lib.build_library()
    model.tallies = openmc.Tallies()
    add = getattr(lib, "add_to_tallies", None) or lib.add_to_tallies_file
    add(model.tallies, merge=True)
    return lib


def export(lib, folder, case):
    """Normalize angular transfer probabilities to track-length collision rates."""
    import openmc

    output = openmc.MGXSLibrary(lib.energy_groups)
    spectra = {}
    with openmc.StatePoint(folder / "statepoint.2200.h5") as sp:
        if (sp.seed, sp.n_particles, sp.n_inactive, sp.current_batch) != (
                SEEDS[case], 20000, 200, 2200):
            raise ValueError(f"Unexpected statepoint for {case}")
        lib.load_from_statepoint(sp)
        for mat in lib.domains:
            temp = mat.temperature
            name = f"mat{mat.id}"
            total_xs = lib.get_mgxs(mat, "total")
            flux = total_xs.tallies["flux"].mean.ravel()[::-1]
            if not np.all(np.isfinite(flux) & (flux > 0)):
                raise ValueError(f"Insufficient flux statistics for {case} {name}")
            spectra[name] = flux / flux.sum()
            total = total_xs.get_xs().ravel()
            absorption = lib.get_mgxs(mat, "absorption").get_xs().ravel()
            scatter = lib.get_mgxs(mat, "nu-scatter matrix")
            moments = np.stack([scatter.get_xs(moment=i) for i in range(4)], axis=-1)
            mult = lib.get_mgxs(mat, "multiplicity matrix").get_xs()
            collisions = np.divide(moments[:, :, 0], mult, out=np.zeros_like(mult), where=mult > 0)
            rows = collisions.sum(axis=1)
            scale = np.divide(total - absorption, rows, out=np.ones_like(total), where=rows > 0)
            moments *= scale[:, None, None]
            if not np.all(np.isfinite(moments)) or np.any(moments[:, :, 0] < 0):
                raise ValueError(f"Invalid transfer data for {case} {name}")
            missing = np.count_nonzero((rows == 0) & (total > absorption))
            print(f"{case} {name} unsampled scattering rows {missing}")
            xs = openmc.XSdata(name, lib.energy_groups, temperatures=[temp])
            xs.order = 3
            xs.set_total(total, temp)
            xs.set_absorption(absorption, temp)
            xs.set_scatter_matrix(moments, temp)
            xs.set_multiplicity_matrix(mult, temp)
            if mat.id in (10, 11, 12):
                for reaction, setter in [("fission", xs.set_fission),
                                         ("nu-fission", xs.set_nu_fission),
                                         ("kappa-fission", xs.set_kappa_fission),
                                         ("chi", xs.set_chi)]:
                    values = lib.get_mgxs(mat, reaction).get_xs().ravel()
                    if not np.all(np.isfinite(values) & (values >= 0)) or values.sum() <= 0:
                        raise ValueError(f"Invalid {reaction} for {case} {name}")
                    setter(values / values.sum() if reaction == "chi" else values, temp)
            output.add_xsdata(xs)
    output.export_to_hdf5(str(folder / "mgxs.h5"))
    np.savez_compressed(folder / "spectra.npz", **spectra)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("case", choices=SEEDS)
    parser.add_argument("--threads", type=int, default=8)
    parser.add_argument("--export-only", action="store_true")
    args = parser.parse_args()
    folder = Path(args.case)
    if args.case == "baffle":
        model, selected = baffle()
    elif args.case == "absorber":
        model, selected = absorber()
    else:
        model, selected = model_1d(args.case)
    edges = np.loadtxt(ROOT / "assets/grid600.txt") if args.case.startswith("pin") else None
    lib = library(model, selected, edges)
    if not args.export_only:
        folder.mkdir()
        model.run(cwd=folder, threads=args.threads)
    export(lib, folder, args.case)
