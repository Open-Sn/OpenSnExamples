#!/usr/bin/env python3
"""Kobayashi problem 3, the real benchmark: cases 3i and 3ii with the 10 cm cube source.

NEA/NSC/DOC(2000)4, problem 3 (dog-leg duct): the octant [0, 60] x [0, 100] x [0, 60] cm with
reflecting planes x = 0, y = 0, z = 0 and vacuum elsewhere; source 1 /cm^3/s in the cube
[0, 10]^3 (1000 /s in the octant); total cross section 0.1 /cm in the source and the shield,
1e-4 /cm in the duct (blocks 1 source, 2 duct, 3 shield of the mesh). Table 1: case i is a pure
absorber; case ii has sigma_s = 0.05 /cm (source, shield) and 0.5e-4 /cm (duct), a scattering
ratio of 0.5 everywhere.

The volume source is represented by point sources read from sources_file, written by
`kobayashi_mesh.py sources MESH N OUT.json`: the N^3 tensor Gauss-Legendre points of [0, 10]^3
with strengths 1000 w_i w_j w_k / 8 (sum 1000), all strictly inside the octant (points that fall
on a face of the mesh are split in two halves 2e-2 cm apart, see kobayashi_mesh.py). OpenSn
adds the images of each source across the three reflecting planes, so the octant sees the
unfolded source [-10, 10]^3 of strength 8000, which is the benchmark.

The uncollided flux does not depend on the scattering cross section, so one uncollided run gives
case i (uncollided = total) and the first-collision source of case ii.

Arguments (--py name=value):

    mesh_file        dog-leg mesh (T1, T2 or T3 of the OpenSn test suite)
    sources_file     JSON written by kobayashi_mesh.py
    mode             "uncollided": UncollidedProblem + UncollidedSolver; writes <prefix>.h5 (the
                     uncollided flux, input of "collided") and <prefix>_case_i.json
                     "collided": DiscreteOrdinatesProblem with the first-collision source of
                     uncollided_file and the case ii cross sections; writes <prefix>_case_ii.json
                     with the total flux
                     "sn": discrete ordinates alone, the whole problem with the cube as a
                     volumetric source (block 1, 1 /cm^3/s) and no uncollided flux, as the
                     paper's kobayashi3.py "sn"; writes <prefix>_case_<case>.json
    case             for "sn": "ii" (default, scattering ratio 0.5) or "i" (pure absorber)
    variant          for "uncollided": "SW" (sweep, near-source cells traced with the cell walk;
                     1 rank), "SH" (sweep, material hull; 1 rank), "TH" (every cell traced with
                     the material hull; any number of ranks), "TU" (TH without the conservation
                     correction), "TV" (the cube as a volumetric
                     source, block 1, every cell ray traced over directions; OpenSn with PR 8;
                     sources_file is not used; directions="16x32x8x16" sets
                     volumetric_source_directions). The near-source region of each
                     source for SW and SH is the source cube, as in ../inputs/kobayashi3.py.
    uncollided_file  for "collided"
    n_polar, n_azimuthal   for "collided" and "sn": GLC product quadrature (paper: 4x8, 8x16, 16x32,
                     24x96)
    prefix           output prefix (relative to the working directory)
    slices           1: also sample the slices z = 5, z = 35, x = 35 (0.5 cm cell centres, as
                     runs/fields.npz) into the JSON (72,000 values); default 0
    vtu              1: export the scalar flux to <prefix>_uncollided.pvtu ("uncollided": the
                     case i flux) or <prefix>_total.pvtu ("collided": the case ii total flux
                     phi_g000_m00 and, with uncollided_part, the uncollided flux
                     uncollided_phi_g000_m00 on the same nodes, so that the collided flux is the
                     difference), one .vtu piece per rank, values at the nodes of each cell
                     (discontinuous); default 0
    uncollided_part  for "collided": 1 (default) also solves a problem without scattering that
                     reads the same uncollided file (2x4 directions, zero first-collision
                     source), whose flux is the uncollided flux on this partition; its samples go
                     to the JSON under "uncollided" (collided = total - uncollided)
    diagnostics      1: write <prefix>_diagnostics.h5 for "uncollided" (per-cell scale factors of
                     every source; large with many sources); default 0
    hull_tracer_search, hull_tracer_direction_bins   passed to UncollidedProblem when given

Sampled quantities (FieldFunctionGridBased.GetPointValues; a point on a face shared by several
cells gets the average of their values):
    points   the 21 points of Table 4
    lines    3A (x = z = 5, y = 0.25 ... 99.75), 3B (y = 55, z = 5, x = 0.25 ... 59.75),
             3C (y = 95, z = 35, x = 0.25 ... 59.75) and the duct centreline (150 cm from
             (5, 5, 5) to (35, 95, 35), 0.25 cm cell centres per leg): the abscissae of
             runs/fields.npz
    boxes    averages over the 21 boxes of 10 cm centred on the Table 4 points (Hanus et al.
             2019), by tensor Gauss-Legendre sampling of the finite-element flux with m^3 points
             per box, m = 4, 8 and 12 (boxes_m4, ...). The meshes do not conform to the 10 cm
             grid (cells straddle the box faces), so the averages of whole cells cannot be used;
             the orders show the sampling error of the discontinuous piecewise-linear field.
             The source box conforms (block 1): source_box_cells_average is its exact average
             over the cells (FieldFunctionInterpolationVolume).
The log gets "SolverExecuteSeconds=" and "RunDone=".
"""

import json
import math
import sys
import time

if "opensn_console" not in globals():
    from mpi4py import MPI

    size = MPI.COMM_WORLD.size
    rank = MPI.COMM_WORLD.rank
    from pyopensn.aquad import GLCProductQuadrature3DXYZ
    from pyopensn.fieldfunc import FieldFunctionGridBased, FieldFunctionInterpolationVolume
    from pyopensn.logvol import RPPLogicalVolume
    from pyopensn.math import Vector3
    from pyopensn.mesh import FromFileMeshGenerator
    from pyopensn.solver import (DiscreteOrdinatesProblem, SteadyStateSourceSolver,
                                 UncollidedProblem, UncollidedSolver)
    from pyopensn.source import PointSource, VolumetricSource
    from pyopensn.xs import MultiGroupXS

if "rank" not in globals() or "size" not in globals():
    from mpi4py import MPI

    rank, size = MPI.COMM_WORLD.rank, MPI.COMM_WORLD.size
if "prefix" not in globals():
    prefix = f"kobayashi3_real_{mode}"
slices = int(globals().get("slices", 0))
diagnostics = int(globals().get("diagnostics", 0))
vtu = int(globals().get("vtu", 0))
uncollided_part = int(globals().get("uncollided_part", 1))

SIGMA_T = {1: 0.1, 2: 1.0e-4, 3: 0.1}
SCATTERING_RATIO = {"i": 0.0, "ii": 0.5}  # Table 1
if "case" not in globals():
    case = {"uncollided": "i", "collided": "ii"}.get(mode, "ii")
BOUNDARIES = [
    {"name": "xmin", "type": "reflecting"}, {"name": "xmax", "type": "vacuum"},
    {"name": "ymin", "type": "reflecting"}, {"name": "ymax", "type": "vacuum"},
    {"name": "zmin", "type": "reflecting"}, {"name": "zmax", "type": "vacuum"},
]
# The 21 points of Table 4 (lines 3A, 3B, 3C; (5, 55, 5) belongs to 3A and 3B).
TABLE4_POINTS = ([(5.0, y, 5.0) for y in range(5, 100, 10)]
                 + [(x, 55.0, 5.0) for x in range(15, 60, 10)]
                 + [(x, 95.0, 35.0) for x in range(5, 60, 10)])
CENTERLINE = [(5.0, 5.0, 5.0), (5.0, 55.0, 5.0), (35.0, 55.0, 5.0), (35.0, 55.0, 35.0),
              (35.0, 95.0, 35.0)]
BOX_ORDERS = (4, 8, 12)
H = 0.5  # spacing of the line and slice samples (cell centres, as runs/fields.npz)


def centres(length, h=H):
    return [h / 2 + h * i for i in range(int(round(length / h)))]


def gauss_legendre(m):
    """Nodes and weights of the m-point Gauss-Legendre rule on [-1, 1] (Newton iteration)."""
    nodes, weights = [], []
    for i in range(1, m + 1):
        x = math.cos(math.pi * (i - 0.25) / (m + 0.5))
        for _ in range(100):
            p0, p1 = 1.0, x
            for k in range(2, m + 1):
                p0, p1 = p1, ((2 * k - 1) * x * p1 - (k - 1) * p0) / k
            dp = m * (x * p1 - p0) / (x * x - 1.0)
            dx = p1 / dp
            x -= dx
            if abs(dx) < 1e-16:
                break
        nodes.append(x)
        weights.append(2.0 / ((1.0 - x * x) * dp * dp))
    return nodes, weights


def sample_layout():
    """Named groups of sample points, in order: [(name, [points])]."""
    xs, ys, zs = centres(60.0), centres(100.0), centres(60.0)
    groups = [("points", TABLE4_POINTS),
              ("line_3A", [(5.0, y, 5.0) for y in ys]),
              ("line_3B", [(x, 55.0, 5.0) for x in xs]),
              ("line_3C", [(x, 95.0, 35.0) for x in xs])]
    centre = []
    for a, b in zip(CENTERLINE[:-1], CENTERLINE[1:]):
        length = math.dist(a, b)
        for s in centres(length, 0.25):
            centre.append(tuple(p + s / length * (q - p) for p, q in zip(a, b)))
    groups.append(("centre", centre))
    for m in BOX_ORDERS:
        x, w = gauss_legendre(m)
        local = [5.0 * xi for xi in x]
        pts = []
        for c in TABLE4_POINTS:
            pts += [(c[0] + u, c[1] + v, c[2] + t) for u in local for v in local for t in local]
        groups.append((f"box_m{m}", pts))
    if slices:
        groups.append(("slice_z5", [(x, y, 5.0) for x in xs for y in ys]))
        groups.append(("slice_z35", [(x, y, 35.0) for x in xs for y in ys]))
        groups.append(("slice_x35", [(35.0, y, z) for y in ys for z in zs]))
    return groups


def sample(field):
    """Values of the scalar flux at the sample points; box averages from the Gauss samples."""
    groups = sample_layout()
    flat = [Vector3(*p) for _, pts in groups for p in pts]
    values = [v[0] for v in FieldFunctionGridBased.GetPointValues([field], flat)[0]]
    out, start = {}, 0
    for name, pts in groups:
        out[name] = values[start:start + len(pts)]
        start += len(pts)
    for m in BOX_ORDERS:
        _, w = gauss_legendre(m)
        weights = [a * b * c / 8.0 for a in w for b in w for c in w]
        samples = out.pop(f"box_m{m}")
        n = len(weights)
        out[f"boxes_m{m}"] = [sum(wi * vi for wi, vi in zip(weights, samples[k * n:(k + 1) * n]))
                              for k in range(len(TABLE4_POINTS))]
    out["point_coordinates"] = TABLE4_POINTS
    # The source box is the source block of the mesh (the meshes conform to [0, 10]^3): its exact
    # average from the cells, as a check of the Gauss sampling, which resolves poorly the cells
    # that hold point sources.
    volume = FieldFunctionInterpolationVolume()
    volume.SetOperationType("avg")
    volume.SetLogicalVolume(RPPLogicalVolume(xmin=0.0, xmax=10.0, ymin=0.0, ymax=10.0,
                                             zmin=0.0, zmax=10.0))
    volume.AddFieldFunction(field)
    volume.Execute()
    out["source_box_cells_average"] = volume.GetValue()
    return out


if __name__ == "__main__":
    wall_start = time.perf_counter()
    grid = FromFileMeshGenerator(filename=mesh_file).Execute()
    grid.SetOrthogonalBoundaries()

    xs_map = []
    for block_id, sigma_t in SIGMA_T.items():
        xs = MultiGroupXS()
        xs.CreateSimpleOneGroup(sigma_t=sigma_t, c=SCATTERING_RATIO[case])
        xs_map.append({"block_ids": [block_id], "xs": xs})

    meta = {"mesh_file": mesh_file, "mode": mode, "ranks": size, "prefix": prefix}
    if mode == "uncollided":
        if variant == "TV":
            sources = []
            meta.update({"variant": variant, "n": 0, "num_sources": 0})
        else:
            spec = json.load(open(sources_file))
            sources = [PointSource(location=s["location"], strength=[s["strength"]])
                       for s in spec["sources"]]
            meta.update({"sources_file": sources_file, "n": spec["n"],
                         "num_sources": len(sources), "split_points": len(spec["split"]),
                         "total_strength": spec["total_strength"], "variant": variant})
        options = {
            "SW": {"method": "sweep", "ray_tracer": "cell_walk"},
            "SH": {"method": "sweep", "ray_tracer": "material_hull"},
            "TH": {"method": "ray_trace", "ray_tracer": "material_hull"},
            "TU": {"method": "ray_trace", "ray_tracer": "material_hull",
                   "conservation_correction": False},
            "TV": {"method": "ray_trace", "ray_tracer": "material_hull"},
        }[variant]
        if variant == "TV":
            options["volumetric_sources"] = [VolumetricSource(block_ids=[1], group_strength=[1.0])]
            # "16x32x8x16": near polar, azimuthal, far polar, azimuthal
            if "directions" in globals():
                options["volumetric_source_directions"] = [int(v) for v in directions.split("x")]
        if options["method"] == "sweep":
            cube = RPPLogicalVolume(xmin=0.0, xmax=10.0, ymin=0.0, ymax=10.0, zmin=0.0,
                                    zmax=10.0)
            options["near_source"] = [cube] * len(sources)
        options.update({name: globals()[name] for name in (
            "hull_tracer_search", "hull_tracer_direction_bins") if name in globals()})
        problem = UncollidedProblem(
            mesh=grid,
            num_groups=1,
            groupsets=[{"groups_from_to": [0, 0]}],
            xs_map=xs_map,
            point_sources=sources,
            boundary_conditions=BOUNDARIES,
            exact_near_source_leakage=True,
            scattering_order=0,
            **options,
        )
        solver_args = {"problem": problem, "file_name": f"{prefix}.h5", "progress_interval": 0}
        if diagnostics:
            solver_args["diagnostics_file"] = f"{prefix}_diagnostics.h5"
        solver = UncollidedSolver(**solver_args)
    else:
        quadrature = GLCProductQuadrature3DXYZ(n_polar=n_polar, n_azimuthal=n_azimuthal,
                                               scattering_order=0)
        meta.update({"n_polar": n_polar, "n_azimuthal": n_azimuthal, "case": case})
        if mode == "sn":
            source = {"volumetric_sources": [VolumetricSource(block_ids=[1],
                                                              group_strength=[1.0])]}
        else:
            meta["uncollided_file"] = uncollided_file
            source = {"uncollided_flux": uncollided_file}
        problem = DiscreteOrdinatesProblem(
            mesh=grid,
            num_groups=1,
            groupsets=[
                {
                    "groups_from_to": [0, 0],
                    "angular_quadrature": quadrature,
                    "angle_aggregation_type": "single",
                    "inner_linear_method": "petsc_gmres",
                    "gmres_restart_interval": 30,
                    "l_abs_tol": 1.0e-10,
                    "l_max_its": 300,
                }
            ],
            xs_map=xs_map,
            boundary_conditions=BOUNDARIES,
            options={"verbose_inner_iterations": True},
            **source,
        )
        solver = SteadyStateSourceSolver(problem=problem, compute_balance=True)

    t0 = time.perf_counter()
    solver.Initialize()
    t1 = time.perf_counter()
    solver.Execute()
    t2 = time.perf_counter()
    values = sample(problem.GetScalarFluxFieldFunction()[0])
    fields = problem.GetScalarFluxFieldFunction()
    if mode == "collided" and uncollided_part:
        # The uncollided flux on this partition, as a field of the same mesh: a second problem
        # with no scattering reads the same file; its first-collision source is zero, so its
        # flux is the uncollided flux alone. The collided flux is total - uncollided, node by node.
        xs_map_0 = []
        for block_id, sigma_t in SIGMA_T.items():
            xs = MultiGroupXS()
            xs.CreateSimpleOneGroup(sigma_t=sigma_t, c=0.0)
            xs_map_0.append({"block_ids": [block_id], "xs": xs})
        problem_0 = DiscreteOrdinatesProblem(
            mesh=grid,
            num_groups=1,
            groupsets=[{"groups_from_to": [0, 0],
                        "angular_quadrature": GLCProductQuadrature3DXYZ(
                            n_polar=2, n_azimuthal=4, scattering_order=0),
                        "angle_aggregation_type": "single",
                        "inner_linear_method": "petsc_gmres",
                        "l_abs_tol": 1.0e-10, "l_max_its": 5}],
            xs_map=xs_map_0,
            boundary_conditions=BOUNDARIES,
            uncollided_flux=uncollided_file,
            options={"field_function_prefix": "uncollided"},
        )
        solver_0 = SteadyStateSourceSolver(problem=problem_0)
        solver_0.Initialize()
        solver_0.Execute()
        values["uncollided"] = sample(problem_0.GetScalarFluxFieldFunction()[0])
        fields = fields + problem_0.GetScalarFluxFieldFunction()
    t3 = time.perf_counter()
    if vtu:
        FieldFunctionGridBased.ExportMultipleToPVTU(
            fields, f"{prefix}_{({'uncollided': 'uncollided', 'sn': 'sn'}).get(mode, 'total')}")
    t4 = time.perf_counter()
    meta.update({"vtu_seconds": t4 - t3, "initialize_seconds": t1 - t0, "execute_seconds": t2 - t1,
                 "sampling_seconds": t3 - t2, "wall_seconds": t4 - wall_start})
    if rank == 0:
        with open(f"{prefix}_case_{case}.json", "w") as file:
            json.dump({"meta": meta, **values}, file)
        print(f"SolverExecuteSeconds={t2 - t1:.6f}")
        print(f"SamplingSeconds={t3 - t2:.6f}")
        print(f"RunDone={mode},{size}")
        sys.stdout.flush()
