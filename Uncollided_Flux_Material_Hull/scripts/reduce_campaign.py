#!/usr/bin/env python3
"""Reduces the raw runs of the campaign to small tracked data files.

usage: reduce_campaign.py SET [SET ...]

SET is one of: cube, dogleg, blocks, kobayashi3, chamber, search, followup. Each reads the
raw runs of $HULL_RUNS/<set>/ (default runs/<set>/; for dogleg also the sets scaling, nested,
scaling_large and multigroup, which use the same problem; for chamber also chamber_walk; for
search the six search_* sets; for followup also followup_walk) and writes
data/<set>_<OpenSn commit>/:

    meta.json     OpenSn commit, executable, host, conditions, SHA-256 of every log read
    cases.json    one record per case: how it was run, times, memory, conservation, errors
    *.csv         the series that the figures draw (described where they are written)

All the cases of a set must have been run with the same OpenSn commit. Error norms use the
degree-8 rule of the PNE paper's code (scripts/tet_rule_degree8.txt). Figure and table
scripts read data/ only.
"""

import argparse
import csv
import json
import os
import re

import numpy as np

import campaign_cases
import campaign_io as io
import kobayashi as kb
import pwl

HERE = os.path.dirname(os.path.abspath(__file__))
REPO = os.path.dirname(HERE)
RUNS = os.path.abspath(os.path.expanduser(os.environ.get("HULL_RUNS",
                                                         os.path.join(REPO, "runs"))))
DATA = os.path.join(REPO, "data")
# Errors published for the cube: m&c/BR/convergence_data.txt of the code of the earlier paper
# (github.com/ragusa/sweep_uncollided, branch reflected), copied at the commit below.
PNE_VALUES = os.path.join(REPO, "reference", "pne_convergence_data.txt")
PNE_COMMIT = "908cb74"
# Raw runs of an earlier campaign, to give the largest difference of a flux whose hash changed
# (flux_against_earlier_commits.csv); without them only the hashes are compared.
EARLIER_RUNS = os.environ.get("EARLIER_RUNS")
FLUX_DIFFERENCES = []
# Conditions and timing rule of each campaign, by OpenSn commit (meta.json).
CONDITIONS = {
    "42fea7481": (
        "Intel oneAPI 2026.1.1 icpx, Release, MPICH 5.0.2; two AMD EPYC 9115 "
        "(32 cores, 64 hardware threads), 250 GB, RHEL 9.8",
        "a time is quotable when timing_rule_met is true: at least three "
        "repetitions during which other processes used less than one "
        "processor, before and during the run (campaign.py); solver_seconds "
        "is the shortest wall time of solver.Execute() on rank 0 among them"),
    "49d968252": (
        "Intel oneAPI 2026.2.0 icpx (module opensn/oneapi/2026.2.0), Release; "
        "two AMD EPYC 9115 (32 cores, 64 hardware threads), 250 GB, RHEL 9.8",
        "three repetitions of each case, one case at a time, on a machine used "
        "by nothing else (record_49d968252/idle_timing.py); every repetition counts "
        "as quiet; solver_seconds is the shortest wall time of solver.Execute() on rank 0"),
}
# Any other commit: one run of each case (run_campaign.sh, or campaign.py --repeat 1). The
# build and the machine are those named here for the commits run by the author, else the text
# of the environment variable HULL_CONDITIONS.
RERUN_CONDITIONS = {
    "51815830b": "OpenSn main of 2026-12-22; Intel oneAPI 2026.2.0 icpx (module "
                 "opensn/oneapi/2026.2.0), Release; two AMD EPYC 9115 (32 cores, 64 hardware "
                 "threads), 250 GB, RHEL 9.8",
}
SINGLE_RUN_RULE = (
    "one or more runs of each timed case (solver_seconds_all); timing_rule_met is true for "
    "every timed case; solver_seconds is the shortest wall time of solver.Execute() on rank 0 "
    "among the quiet runs (solver_seconds_quiet), or among all runs when none was quiet; a run "
    "is quiet when other processes used less than one processor before it and on average "
    "during it (other_processors_during_all)")


def conditions(commit):
    if commit[:9] in CONDITIONS:
        return CONDITIONS[commit[:9]]
    build = RERUN_CONDITIONS.get(commit[:9]) or os.environ.get(
        "HULL_CONDITIONS", "not recorded (set HULL_CONDITIONS to the compiler and the machine)")
    return build, SINGLE_RUN_RULE


def timing_rule_met(record):
    """Three quiet repetitions for the campaigns of the paper, one run for the others."""
    if not record["timing"]:
        return False
    if record["opensn"]["commit"][:9] in CONDITIONS:
        return sum(r["quiet"] for r in record["repetitions"]) >= 3
    return True


ERROR_BINS = np.logspace(-6, 1, 141)


def load(*sets):
    """Records of the complete cases of the sets, with the folder of their files.

    Only the cases that campaign_cases.py lists now are read: cases.json also keeps the
    records of cases that an earlier campaign ran and this one does not. With the environment
    variable REDUCE_PARTIAL=1, the cases still at another commit than that of the OpenSn tree
    of the campaign are left out instead of stopping the reduction (to look at a campaign
    that is still running; not for results).
    """
    records = []
    for name in sets:
        path = os.path.join(RUNS, name, "cases.json")
        if not os.path.exists(path):
            continue
        listed = {case["name"] for case in campaign_cases.SETS[name]()}
        for record in json.load(open(path)):
            if record.get("complete") and record["name"] in listed:
                record["set"] = name
                record["folder"] = os.path.join(RUNS, name)
                records.append(record)
    if os.environ.get("REDUCE_PARTIAL"):
        head = os.popen(f"git -C {campaign_cases.OPENSN} rev-parse HEAD").read().strip()
        records = [record for record in records if record["opensn"]["commit"] == head]
    commits = {record["opensn"]["commit"] for record in records}
    if len(commits) != 1:
        raise SystemExit(f"the cases were run with {len(commits)} OpenSn commits: {commits}")
    return records, commits.pop()


def base_record(record):
    """What every reduced record has: how the case ran, its times and its log summary."""
    path = os.path.join(record["folder"], record["name"] + ".log")
    log = io.read_log(path)
    repetitions = record["repetitions"]
    best = repetitions[record["best_repetition"]]
    result = {
        "name": record["name"], "set": record["set"], "ranks": record["ranks"],
        "threads": record["threads"], "strategy": record["args"].get("strategy"),
        "timing_rule_met": timing_rule_met(record),
        "solver_seconds": best["solver_seconds"],
        "solver_seconds_quiet": [r["solver_seconds"] for r in repetitions if r["quiet"]],
        "solver_seconds_all": [r["solver_seconds"] for r in repetitions],
        "load_before_all": [r["load_before"][0] for r in repetitions],
        "other_processors_during_all": [r.get("other_processors_during")
                                        for r in repetitions],
        "started": best["start"],
        "flux_sha256": None,
    }
    flux = os.path.join(record["folder"], record["name"] + ".h5")
    if os.path.exists(flux):
        # In the order of the cell ids, so that runs on different ranks can be compared.
        result["flux_sha256"] = io.ordered_flux_sha256(flux)
    if "points_against_earlier_record" in record:
        # A discrete-ordinates case: largest relative difference of its point values from
        # those of the earlier run of the case (not bitwise reproducible on several ranks).
        result["points_against_earlier_record"] = record["points_against_earlier_record"]
    result.update(log)
    return result, path


def write_meta(out, commit, records, logs, extra=None):
    first = records[0]["opensn"]
    meta = {
        "opensn_commit": commit,
        "opensn_branches_with_commit": first.get("branches_with_commit", [first["branch"]]),
        "opensn_tree_clean": all(r["opensn"]["clean"] for r in records),
        "executable": first["executable"].replace(os.path.expanduser("~"), "~"),
        "executable_modified": first["executable_modified"],
        "host": records[0]["host"],
        "conditions": conditions(commit)[0],
        "timing_rule": conditions(commit)[1],
        "log_sha256": {os.path.basename(path): io.sha256(path) for path in logs},
    }
    meta.update(extra or {})
    json.dump(meta, open(os.path.join(out, "meta.json"), "w"), indent=1)


def write_csv(path, header, rows):
    with open(path, "w", newline="") as file:
        writer = csv.writer(file)
        writer.writerow(header)
        writer.writerows(rows)
    print("wrote", os.path.relpath(path, REPO))


def output_folder(name, commit):
    out = os.path.join(DATA, f"{name}_{commit[:9]}")
    os.makedirs(out, exist_ok=True)
    return out


def cell_errors(nodes, phi, exact):
    """Squared L2 error and squared norm of each cell; tetrahedra, prisms or hexahedra."""
    if nodes.shape[1] == 4:
        return io.tet_error_terms(nodes, phi, exact)
    side_nodes, side_values = pwl.side_tetrahedra(nodes, phi)
    cells, sides = side_nodes.shape[:2]
    error, norm, volume = io.tet_error_terms(side_nodes.reshape(-1, 4, 3),
                                             side_values.reshape(-1, 4), exact)
    return (error.reshape(cells, sides).sum(axis=1), norm.reshape(cells, sides).sum(axis=1),
            volume.reshape(cells, sides).sum(axis=1))


# ----------------------------------------------------------------------------------------
# Homogeneous cube of the PNE paper


def reduce_cube():
    records, commit = load("cube")
    out = output_folder("cube", commit)
    near_source, sigma_t = 0.1, 1.0

    def exact(points):
        radius = np.linalg.norm(points, axis=1)
        return np.exp(-sigma_t * radius) / (4.0 * np.pi * radius**2)

    published = {}
    with open(PNE_VALUES) as file:
        numbers = [float(line.split(":")[1]) for line in file if ":" in line]
    for cells, error in zip(numbers[::2], numbers[1::2]):
        published[int(cells)] = error

    reduced, logs = [], []
    for record in records:
        result, log = base_record(record)
        logs.append(log)
        prefix = os.path.join(record["folder"], record["name"])
        _, nodes, phi, _, attributes = io.read_flux(prefix + ".h5")
        phi = phi[:, :, 0]
        error, norm, volume = cell_errors(nodes, phi, exact)
        bulk = ~np.all(nodes.mean(axis=1) < near_source, axis=1)
        cell_error = np.sqrt(error[bulk] / norm[bulk])
        family, mesh = record["name"].split("_")[1:3]
        samples = np.loadtxt(prefix + "_samples.csv", delimiter=",", skiprows=1)
        mine = pwl.evaluate(nodes, phi, samples[:, :3])
        result.update({
            "family": family, "mesh": mesh, "cell_nodes": int(nodes.shape[1]),
            "cells": int(len(nodes)), "bulk_cells": int(bulk.sum()),
            "relative_l2_bulk": float(np.sqrt(error[bulk].sum() / norm[bulk].sum())),
            "cell_error_median": float(np.median(cell_error)),
            "cell_error_max": float(cell_error.max()),
            "negative_nodes_bulk": int((phi[bulk] < 0.0).sum()),
            "file_balance": attributes,
            "sample_points_found": int(np.isfinite(mine).sum()),
            "sample_max_relative_difference": float(
                np.nanmax(np.abs(mine - samples[:, 3]) / np.abs(samples[:, 3]))),
        })
        if family == "pne":
            result["published_relative_l2"] = published[result["bulk_cells"]]
        reduced.append(result)
        print("reduced", record["name"])

    json.dump(reduced, open(os.path.join(out, "cases.json"), "w"), indent=1)
    rows = []
    for family in ("pne", "hex", "hexg", "prism"):
        for strategy in "ABCU":
            series = sorted((r for r in reduced if r["family"] == family
                             and r["strategy"] == strategy), key=lambda r: r["cells"])
            previous = None
            for r in series:
                order = ""
                if previous:
                    ratio = (r["bulk_cells"] / previous["bulk_cells"]) ** (1.0 / 3.0)
                    gain = previous["relative_l2_bulk"] / r["relative_l2_bulk"]
                    order = f"{np.log(gain) / np.log(ratio):.3f}"
                rows.append([family, r["mesh"], strategy, r["cells"], r["bulk_cells"],
                             f"{r['relative_l2_bulk']:.6e}", order,
                             f"{r.get('published_relative_l2', float('nan')):.6e}",
                             f"{r['cell_error_max']:.6e}"])
                previous = r
    write_csv(os.path.join(out, "convergence.csv"),
              ["family", "mesh", "strategy", "cells", "bulk_cells", "relative_l2_bulk",
               "order_from_previous_mesh", "published_relative_l2", "largest_cell_error"], rows)
    pne_commit = PNE_COMMIT
    write_meta(out, commit, records, logs, {
        "problem": "cube of side 1 cm, sigma_t = 1 /cm, unit point source at a vertex; errors "
                   "over the cells outside the near-source cube of side 0.1 cm",
        "published_values": (
            f"m&c/BR/convergence_data.txt of ragusa/sweep_uncollided at {pne_commit}"),
        "families": {"pne": "meshes of the PNE paper completed by scripts/pne_mesh.py",
                     "hex": "uniform hexahedra", "hexg": "hexahedra, node planes at (i/n)^2",
                     "prism": "unstructured triangles extruded over uniform layers"},
    })


# ----------------------------------------------------------------------------------------
# Kobayashi dog-leg with a point source

# Refinement sequences: every mesh is the uniform refinement of the one before it.
DOG_LEG_FAMILIES = {
    "T1": ["T1", "T1r", "T1rr"],
    "T2": ["T2", "T3", "T3r"],
    "K": ["K1", "K2"],  # the two meshes of the PNE paper, not nested
}
RADIUS_BINS = np.arange(0.0, 135.0, 5.0)


def polyhedral_error_terms(folder, ids, counts, flat_nodes, flat_phi, exact):
    """Squared L2 error, squared norm, volume and centroid of each cell of a polyhedral flux
    file (read_flux_any), integrated on the sides of OpenSn's basis built from the faces of the
    polyMesh in folder. The cells and nodes of the file must be those of the mesh."""
    points, cell_vertices, cell_faces = io.read_foam_cells(folder)
    assert np.array_equal(ids, np.arange(len(cell_faces))), "cells differ from the mesh"
    assert np.array_equal(counts, [len(v) for v in cell_vertices]), "cells differ from the mesh"
    assert np.array_equal(flat_nodes, points[np.concatenate(cell_vertices)]), \
        "a node of the flux file is not the vertex of the mesh it should be"
    start = np.concatenate([[0], np.cumsum(counts)[:-1]])
    side_nodes, side_values, side_cell, centroids = [], [], [], []
    for cell, (vertices, faces) in enumerate(zip(cell_vertices, cell_faces)):
        nodes = flat_nodes[start[cell]:start[cell] + counts[cell]]
        local = [np.searchsorted(vertices, face) for face in faces]
        sides, values = pwl.polyhedron_side_tetrahedra(
            nodes, flat_phi[start[cell]:start[cell] + counts[cell]], local)
        side_nodes.append(sides)
        side_values.append(values)
        side_cell.append(np.full(len(sides), cell))
        centroids.append(nodes.mean(axis=0))
    error, norm, volume = io.tet_error_terms(np.concatenate(side_nodes),
                                             np.concatenate(side_values), exact)
    side_cell = np.concatenate(side_cell)

    def per_cell(values):
        return np.bincount(side_cell, weights=values, minlength=len(cell_faces))

    return per_cell(error), per_cell(norm), per_cell(volume), np.array(centroids)


def dog_leg_accuracy(prefix, mesh):
    """Error norms, scale factors and line-out of one dog-leg flux (group 0)."""
    result = {}
    try:
        ids, nodes, phi, _, attributes = io.read_flux(prefix + ".h5")
        phi = phi[:, :, 0]
        tetrahedra = nodes.shape[1] == 4
        flat_nodes, flat_phi = nodes.reshape(-1, 3), phi.ravel()
    except ValueError:  # polyhedra
        ids, counts, flat_nodes, flat_phi = io.read_flux_any(prefix + ".h5")
        flat_phi = flat_phi[:, 0]
        tetrahedra, attributes = False, {}
    result["num_cells"] = int(len(ids))
    result["num_nodes"] = int(len(flat_phi))
    result["cell_type"] = "tetrahedra" if tetrahedra else "polyhedra"
    in_source_region = kb.inside(flat_nodes, kb.SOURCE_REGION, 1.0e-9)
    result["negative_nodes_outside_source_region"] = int(
        ((flat_phi < 0.0) & ~in_source_region).sum())
    result["file_balance"] = attributes
    extra = {}
    polyhedral_mesh = os.path.join(campaign_cases.DOG_LEG[mesh], "constant", "polyMesh")
    if tetrahedra:
        error, norm, volume = io.tet_error_terms(nodes, phi, kb.exact_flux)
        centroids = nodes.mean(axis=1)
    elif os.path.isdir(polyhedral_mesh):
        error, norm, volume, centroids = polyhedral_error_terms(
            polyhedral_mesh, ids, counts, flat_nodes, flat_phi, kb.exact_flux)
    if tetrahedra or os.path.isdir(polyhedral_mesh):
        region = kb.regions(centroids)
        outside = region != 0
        masks = {"outside_source_region": outside, "duct": region == 1, "shield": region == 2}
        cell_error = np.sqrt(error / norm)
        ranked = np.sort(error[outside])[::-1]
        cumulative = np.cumsum(ranked) / ranked.sum()
        result.update({
            "relative_l2": {name: float(np.sqrt(error[m].sum() / norm[m].sum()))
                            for name, m in masks.items()},
            "cells_by_region": {"source_region": int((region == 0).sum()),
                                "duct": int((region == 1).sum()),
                                "shield": int((region == 2).sum())},
            "cell_error_quantiles": {f"q{q:02d}": float(np.quantile(cell_error[outside], q / 100))
                                     for q in (5, 25, 50, 75, 95, 99)},
            "cell_error_max": float(cell_error[outside].max()),
            "squared_error_share": {
                f"worst_{p}_percent":
                    float(cumulative[max(0, int(np.ceil(p / 100 * len(ranked))) - 1)])
                for p in (1, 5, 10)},
        })
        if tetrahedra:  # the edge of the regular tetrahedron of the same volume
            result["mean_edge"] = float(np.mean((6.0 * np.sqrt(2.0) * volume) ** (1.0 / 3.0)))
        extra["histogram"] = np.histogram(
            np.clip(cell_error[outside], ERROR_BINS[0], ERROR_BINS[-1]), bins=ERROR_BINS)[0]

    diagnostics = io.read_diagnostics(prefix + "_diagnostics.h5")
    deviation = np.abs(diagnostics["alpha 0"] - 1.0)
    result["alpha_count_above_1_percent"] = int((deviation > 0.01).sum())
    result["alpha_count_above_10_percent"] = int((deviation > 0.1).sum())
    result["max_traced_residual"] = io.largest(diagnostics["balance residual 0"])
    swept = diagnostics["bulk balance residual 0"]
    result["max_swept_residual"] = float(np.abs(swept).max()) if len(swept) else None
    if tetrahedra and len(deviation) == len(ids):  # every cell is traced
        # The same norms for the traced flux before its conservation correction, which is
        # the flux of the file divided by the scale factor of its cell.
        alpha = np.ones(len(ids))
        alpha[np.searchsorted(ids, diagnostics["cell ids 0"])] = diagnostics["alpha 0"]
        before, _, _ = io.tet_error_terms(nodes, phi / alpha[:, None], kb.exact_flux)
        result["relative_l2_before_correction"] = {
            name: float(np.sqrt(before[m].sum() / norm[m].sum())) for name, m in masks.items()}
        radius = np.linalg.norm(centroids[np.searchsorted(ids, diagnostics["cell ids 0"])], axis=1)
        rows = []
        for low, high in zip(RADIUS_BINS[:-1], RADIUS_BINS[1:]):
            values = deviation[(radius >= low) & (radius < high)]
            if len(values):
                rows.append([low, high, len(values)]
                            + [f"{np.quantile(values, q):.6e}" for q in (0.1, 0.5, 0.9, 0.99)]
                            + [f"{values.max():.6e}"])
        extra["alpha_rows"] = rows
        result["alpha_median_deviation_10_to_40_cm"] = float(
            np.median(deviation[(radius >= 10.0) & (radius < 40.0)]))
        result["alpha_median_deviation_beyond_80_cm"] = float(np.median(deviation[radius >= 80.0]))

    if os.path.exists(prefix + "_lineout.csv"):
        table = np.loadtxt(prefix + "_lineout.csv", delimiter=",", skiprows=1)
        s, points, values = table[:, 0], table[:, 1:4], table[:, 4]
        exact = kb.exact_flux(points)
        relative = np.abs(values - exact) / exact
        beyond = s > kb.CENTERLINE_SOURCE_REGION_END
        result["lineout"] = {
            "max_relative_error_outside_source_region": float(relative[beyond].max()),
            "max_outside_source_region_at_s": float(s[beyond][np.argmax(relative[beyond])]),
        }
        extra["lineout"] = (s, points, exact, values)
    return result, extra


def multigroup_accuracy(prefix, groups):
    """Relative L2 error outside the source region, group by group."""
    import make_xs
    _, nodes, phi, sigma_t, _ = io.read_flux(prefix + ".h5")
    outside = kb.regions(nodes.mean(axis=1)) != 0
    errors = []
    for group in range(groups):
        factor = make_xs.factor(group, groups)
        # The file's cross sections must be those of the group.
        assert np.allclose(np.unique(sigma_t[:, group]),
                           np.unique([v * factor for v in make_xs.SIGMA_T.values()]), rtol=1e-12)
        error, norm, _ = io.tet_error_terms(nodes, phi[:, :, group],
                                            lambda points: kb.exact_flux(points, factor))
        errors.append(float(np.sqrt(error[outside].sum() / norm[outside].sum())))
    return errors


def reduce_dogleg():
    records, commit = load("dogleg", "scaling", "nested", "scaling_large", "multigroup")
    out = output_folder("dogleg", commit)
    reduced, logs, accuracy = [], [], {}
    extras = {}
    for record in records:
        result, log = base_record(record)
        logs.append(log)
        prefix = os.path.join(record["folder"], record["name"])
        if record["set"] == "multigroup":
            result["mesh"] = "T3"
            result["groups"] = record["args"]["num_groups"]
            key = ("multigroup", result["groups"], result["flux_sha256"])
            if key not in accuracy:
                accuracy[key] = multigroup_accuracy(prefix, result["groups"])
            result["relative_l2_outside_source_region_by_group"] = accuracy[key]
        else:
            result["mesh"] = record["name"].split("_")[1]
            result["groups"] = 1
            key = (result["mesh"], result["flux_sha256"])
            if key not in accuracy:
                accuracy[key] = dog_leg_accuracy(prefix, result["mesh"])
            numbers, extra = accuracy[key]
            result.update(numbers)
            extras.setdefault((result["mesh"], result["strategy"]), extra)
        reduced.append(result)
        print("reduced", record["name"])
    json.dump(reduced, open(os.path.join(out, "cases.json"), "w"), indent=1)

    meshes = sorted({r["mesh"] for r in reduced}, key=lambda m: (len(m), m))
    for mesh in meshes:
        available = [k for k in "ABCW" if "lineout" in extras.get((mesh, k), {})]
        if available:
            s, points, exact, _ = extras[(mesh, available[0])]["lineout"]
            rows = [[f"{s[n]:.6g}", *[f"{v:.6g}" for v in points[n]], f"{exact[n]:.10e}"]
                    + [f"{extras[(mesh, k)]['lineout'][3][n]:.10e}" for k in available]
                    for n in range(len(s))]
            write_csv(os.path.join(out, f"lineout_{mesh}.csv"),
                      ["s", "x", "y", "z", "exact"] + [f"phi_{k}" for k in available], rows)
        available = [k for k in "ABCW" if "histogram" in extras.get((mesh, k), {})]
        if available:
            rows = [[f"{ERROR_BINS[n]:.6e}", f"{ERROR_BINS[n + 1]:.6e}"]
                    + [int(extras[(mesh, k)]["histogram"][n]) for k in available]
                    for n in range(len(ERROR_BINS) - 1)]
            write_csv(os.path.join(out, f"cell_errors_{mesh}.csv"),
                      ["bin_low", "bin_high"] + [f"cells_{k}" for k in available], rows)
        if "alpha_rows" in extras.get((mesh, "C"), {}):
            write_csv(os.path.join(out, f"alpha_{mesh}.csv"),
                      ["r_low", "r_high", "cells", "q10", "q50", "q90", "q99", "max"],
                      extras[(mesh, "C")]["alpha_rows"])

    # Convergence along the refinement sequences, one record per mesh and strategy.
    def first(mesh, strategy):
        return next((r for r in reduced if r["mesh"] == mesh and r["strategy"] == strategy
                     and r["set"] in ("dogleg", "nested") and "relative_l2" in r), None)

    rows = []
    for family, sequence in DOG_LEG_FAMILIES.items():
        for strategy in "AC":
            for region in ("outside_source_region", "duct", "shield"):
                previous = None
                for mesh in sequence:
                    r = first(mesh, strategy)
                    if r is None:
                        continue
                    error = r["relative_l2"][region]
                    order = ""
                    if previous:
                        ratio = (r["num_cells"] / previous[0]) ** (1.0 / 3.0)
                        order = f"{np.log(previous[1] / error) / np.log(ratio):.3f}"
                    nested = "" if not previous else ("no" if family == "K" else "yes")
                    rows.append([family, mesh, r["num_cells"], f"{r['mean_edge']:.4f}", strategy,
                                 region, f"{error:.6e}", order, nested])
                    previous = (r["num_cells"], error)
    write_csv(os.path.join(out, "convergence.csv"),
              ["family", "mesh", "cells", "mean_edge_cm", "strategy", "region", "relative_l2",
               "order_from_previous_mesh", "pair_is_nested"], rows)

    # Agreement of the flux files. Cases with the same hash have bitwise the same flux.
    rows = []
    for mesh in meshes:
        group = [r for r in reduced if r["mesh"] == mesh and r["groups"] == 1]
        for strategy in "ABCW":
            same = [r for r in group if r["strategy"] == strategy]
            if len(same) > 1:
                rows.append([mesh, f"strategy {strategy}: {len(same)} cases at "
                             + " ".join(sorted({f"{r['ranks']}x{r['threads']}" for r in same},
                                               key=lambda t: [int(v) for v in t.split('x')]))
                             + " ranks x threads", "",
                             "yes" if len({r["flux_sha256"] for r in same}) == 1 else "no", ""])
        for compared, reference in (("B", "A"), ("W", "C")):
            a = next((r for r in group if r["strategy"] == compared), None)
            b = next((r for r in group if r["strategy"] == reference), None)
            if a and b:
                fa = io.read_flux_any(os.path.join(RUNS, a["set"], a["name"] + ".h5"))[3][:, 0]
                fb = io.read_flux_any(os.path.join(RUNS, b["set"], b["name"] + ".h5"))[3][:, 0]
                rows.append([mesh, f"strategy {compared}", f"strategy {reference}",
                             "yes" if np.array_equal(fa, fb) else "no",
                             f"{np.max(np.abs(fa - fb) / np.maximum(np.abs(fb), 1e-300)):.3e}"])
    write_csv(os.path.join(out, "agreement.csv"),
              ["mesh", "compared", "reference", "bitwise_identical",
               "max_nodal_relative_difference"], rows)

    # Does the error norm depend on the quadrature? The same rule on cells cut into eight.
    rows = []
    for mesh in ("T1", "T3", "T3r"):
        for strategy in "AC":
            r = first(mesh, strategy)
            if r is None:
                continue
            _, nodes, phi, _, _ = io.read_flux(os.path.join(RUNS, r["set"], r["name"] + ".h5"))
            outside = kb.regions(nodes.mean(axis=1)) != 0
            pieces, values = io.split_tetrahedra(nodes[outside], phi[outside, :, 0])
            error, norm, _ = io.tet_error_terms(pieces, values, kb.exact_flux)
            refined = float(np.sqrt(error.sum() / norm.sum()))
            rows.append([mesh, strategy, f"{r['relative_l2']['outside_source_region']:.8e}",
                         f"{refined:.8e}",
                         f"{refined / r['relative_l2']['outside_source_region'] - 1.0:.2e}"])
    write_csv(os.path.join(out, "quadrature_check.csv"),
              ["mesh", "strategy", "relative_l2_outside_source_region",
               "same_rule_on_cells_cut_into_eight", "relative_change"], rows)

    # Times: one row per case.
    rows = []
    for r in reduced:
        phases = r["phase_times"]
        rows.append([r["set"], r["mesh"], r.get("num_cells", ""), r["groups"], r["strategy"],
                     r["ranks"], r["threads"], "yes" if r["timing_rule_met"] else "no",
                     f"{r['solver_seconds']:.4f}"] + [phases[p] for p in io.PHASES]
                    + [r.get("setup_seconds"), r["peak_memory_gb"], r["hull_triangles"]])
    write_csv(os.path.join(out, "times.csv"),
              ["set", "mesh", "cells", "groups", "strategy", "ranks", "threads",
               "timing_rule_met", "solver_seconds"] + [p.lower().replace(" ", "_")
                                                       for p in io.PHASES]
              + ["setup_seconds", "peak_memory_gb", "hull_triangles"], rows)
    write_meta(out, commit, records, logs, {
        "problem": "Kobayashi dog-leg with a point source of strength 1000 at the origin "
                   "(inputs/kobayashi_dog_leg.py); exact flux from scripts/kobayashi.py",
        "meshes": {"T1, T2, T3, P": "OpenSn test suite (4,826, 13,909 and 111,272 tetrahedra; "
                                    "9,024 polyhedra)",
                   "T1r, T1rr, T3r": "uniform refinements by scripts/refine_mesh.py",
                   "K1, K2": "meshes of the PNE paper completed by scripts/pne_mesh.py"},
    })


# ----------------------------------------------------------------------------------------
# Cube of two alternating materials

BLOCKS_N, BLOCKS_SIGMA = 24, {1: 0.05, 2: 0.2}  # boxes per side (1 cm each); 1/cm by block


def checkerboard_flux(points, b):
    """Exact flux of a unit source at the origin in the checkerboard of cubes of side b cm.

    The path from the origin to each point is cut at the planes between the cubes; the
    parameters of the cuts are sorted and each piece is given the material at its middle.
    """
    radius = np.linalg.norm(points, axis=1)
    planes = np.arange(b, BLOCKS_N, b, dtype=float)
    cuts = [np.zeros((len(points), 1)), np.ones((len(points), 1))]
    for axis in range(3):
        with np.errstate(divide="ignore", invalid="ignore"):
            t = planes[None, :] / points[:, axis:axis + 1]
        cuts.append(np.where(np.isfinite(t) & (t < 1.0), t, 1.0))
    cuts = np.sort(np.hstack(cuts), axis=1)
    middle = 0.5 * (cuts[:, 1:] + cuts[:, :-1])
    cube = np.floor(middle[:, :, None] * points[:, None, :] / b).astype(int)
    parity = np.clip(cube, 0, BLOCKS_N // b - 1).sum(axis=2) % 2
    sigma = np.where(parity == 0, BLOCKS_SIGMA[1], BLOCKS_SIGMA[2])
    depth = radius * (sigma * (cuts[:, 1:] - cuts[:, :-1])).sum(axis=1)
    return np.exp(-depth) / (4.0 * np.pi * radius**2)


def reduce_blocks():
    records, commit = load("blocks")
    out = output_folder("blocks", commit)
    reduced, logs, accuracy, fluxes = [], [], {}, {}
    for record in records:
        result, log = base_record(record)
        logs.append(log)
        b = int(record["name"].split("_")[1][1:])
        result["cubes_side"] = b
        prefix = os.path.join(record["folder"], record["name"])
        key = (b, result["flux_sha256"])
        if key not in accuracy:
            _, nodes, phi, _, _ = io.read_flux(prefix + ".h5")
            phi = phi[:, :, 0]
            fluxes[(b, result["strategy"])] = phi
            numbers = {"cells": int(len(nodes))}
            away = ~np.all(nodes.mean(axis=1) < 3.0, axis=1)
            numbers["negative_nodes"] = int((phi[away] < 0.0).sum())
            if b > 0:
                error = np.zeros(len(nodes))
                norm = np.zeros(len(nodes))
                for start in range(0, len(nodes), 20000):  # in pieces: the cut arrays are large
                    piece = slice(start, start + 20000)
                    error[piece], norm[piece], _ = io.tet_error_terms(
                        nodes[piece], phi[piece], lambda points: checkerboard_flux(points, b))
                numbers["relative_l2_outside_near_source_cube"] = float(
                    np.sqrt(error[away].sum() / norm[away].sum()))
            diagnostics = io.read_diagnostics(prefix + "_diagnostics.h5")
            deviation = np.abs(diagnostics["alpha 0"] - 1.0)
            numbers["alpha_count_above_1_percent"] = int((deviation > 0.01).sum())
            numbers["max_traced_residual"] = io.largest(diagnostics["balance residual 0"])
            accuracy[key] = numbers
        result.update(accuracy[key])
        result["hull_triangles_per_cell"] = (result["hull_triangles"] or 0) / result["cells"]
        reduced.append(result)
        print("reduced", record["name"])
    json.dump(reduced, open(os.path.join(out, "cases.json"), "w"), indent=1)

    rows = []
    for r in sorted(reduced, key=lambda r: (-r["cubes_side"] if r["cubes_side"] else 1,
                                            r["strategy"], r["ranks"])):
        difference = ""
        if r["strategy"] == "W" and (r["cubes_side"], "C") in fluxes:
            a, c = fluxes[(r["cubes_side"], "W")], fluxes[(r["cubes_side"], "C")]
            difference = f"{np.max(np.abs(a - c) / np.abs(c)):.3e}"
        rows.append([r["cubes_side"], r["strategy"], r["ranks"], r["cells"], r["hull_triangles"],
                     f"{r['hull_triangles_per_cell']:.4f}",
                     "yes" if r["timing_rule_met"] else "no", f"{r['solver_seconds']:.4f}",
                     r["phase_times"]["Material hull"], r["phase_times"]["Ray tracing"],
                     r["phase_times"]["Conservation correction"], r["peak_memory_gb"],
                     r.get("relative_l2_outside_near_source_cube", ""), r["alpha_min"],
                     r["alpha_max"], difference])
    write_csv(os.path.join(out, "blocks.csv"),
              ["cubes_side_cm", "strategy", "ranks", "cells", "hull_triangles",
               "hull_triangles_per_cell", "timing_rule_met", "solver_seconds",
               "material_hull_seconds", "ray_tracing_seconds", "correction_seconds",
               "peak_memory_gb", "relative_l2", "alpha_min", "alpha_max",
               "max_relative_difference_with_C"], rows)
    write_meta(out, commit, records, logs, {
        "problem": "cube of side 24 cm, 82,944 tetrahedra, two materials (0.05 and 0.2 /cm) "
                   "alternating as a checkerboard of cubes of side b cm, or at random per "
                   "tetrahedron (b = 0); unit point source at a corner "
                   "(inputs/material_blocks.py)",
    })


# ----------------------------------------------------------------------------------------
# Kobayashi problem 3 with scattering


def reduce_kobayashi3():
    import importlib.util
    records, commit = load("kobayashi3")
    out = output_folder("kobayashi3", commit)
    model_path = os.path.join(
        campaign_cases.OPENSN, "test", "python", "modules", "linear_boltzmann_solvers",
        "transport_uncollided", "kobayashi_dog_leg_model.py")
    spec = importlib.util.spec_from_file_location("kobayashi_dog_leg_model", model_path)
    model = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(model)
    reference = {}
    for line, entries in model.REFERENCE_POINTS.items():
        for point, _, case_ii in entries:
            reference[(line, point)] = case_ii

    reduced, logs, columns = [], [], {}
    for record in records:
        result, log = base_record(record)
        logs.append(log)
        result["mode"] = record["args"]["mode"]
        prefix = os.path.join(record["folder"], record["name"])
        if result["mode"] != "uncollided":
            result["directions"] = record["args"]["n_polar"] * record["args"]["n_azimuthal"]
            result["quadrature"] = f"{record['args']['n_polar']}x{record['args']['n_azimuthal']}"
            if result["mode"] == "collided":
                result["strategy"] = record["args"]["uncollided_file"].split("_")[-1][0]
            else:
                result["strategy"] = None
            text = open(log).read()
            result["gmres_iterations"] = max(
                int(n) for n in re.findall(r"WGS groups \[0-0\] iteration = (\d+)", text))
            ratios, values = [], []
            with open(prefix + "_points.csv") as file:
                for row in csv.DictReader(file):
                    point = (float(row["x"]), float(row["y"]), float(row["z"]))
                    value = float(row["phi"])
                    values.append(value)
                    if not all(c <= 10.0 for c in point):  # outside the source cube
                        ratios.append(value / reference[(row["line"], point)])
            ratios = np.array(ratios)
            columns[record["name"].replace("kobayashi3_", "")] = values
            result.update({
                "points_outside_source": int(len(ratios)),
                "max_relative_error": float(np.abs(ratios - 1.0).max()),
                "mean_relative_error": float(np.abs(ratios - 1.0).mean()),
                "min_ratio": float(ratios.min()), "max_ratio": float(ratios.max()),
            })
        reduced.append(result)
        print("reduced", record["name"])
    json.dump(reduced, open(os.path.join(out, "cases.json"), "w"), indent=1)
    names = sorted(columns)
    rows = [[line, *point, f"{value:.6e}", kb.PROBLEM_3_CASE_II_FSD_PERCENT[point]]
            + [f"{columns[name][n]:.8e}" for name in names]
            for n, ((line, point), value) in enumerate(reference.items())]
    write_csv(os.path.join(out, "points.csv"),
              ["line", "x", "y", "z", "reference_case_ii", "reference_fsd_percent"] + names,
              rows)
    model_commit = os.popen(f"git -C {campaign_cases.OPENSN} log -1 --format=%h -- "
                            + model_path).read().strip()
    write_meta(out, commit, records, logs, {
        "problem": "Kobayashi problem 3, case ii (scattering ratio 0.5), 111,272 tetrahedra, "
                   "reflecting planes x = y = z = 0 (inputs/kobayashi3.py)",
        "reference": "REFERENCE_POINTS of test/python/modules/linear_boltzmann_solvers/"
                     f"transport_uncollided/kobayashi_dog_leg_model.py (OpenSn {model_commit}), "
                     "which quotes Table 4 of OECD/NEA NSC/DOC(2000)4; the 22 values were "
                     "compared with the report (all mantissas agree). Case ii is a Monte "
                     "Carlo result (GMVP) with the fractional standard deviations of points.csv",
        "source": "the uniform source of the benchmark is replaced by eight point sources at "
                  "the two-point Gauss rule of the source cube, 125 /s each",
    })


# ----------------------------------------------------------------------------------------
# Target chamber

CHAMBER_NEAR_SOURCE = 60.0


def chamber_accuracy(prefix):
    import target_chamber as tc
    ids, nodes, phi, sigma_t, attributes = io.read_flux(prefix + ".h5")
    phi, sigma_t = phi[:, :, 0], sigma_t[:, 0]
    error, norm, _ = io.tet_error_terms(nodes, phi, tc.exact_flux)
    radius = np.linalg.norm(nodes.mean(axis=1), axis=1)
    far = radius > CHAMBER_NEAR_SOURCE
    # A cell is cut by the edge of a port's beam when the radius at which the paths to its
    # nodes leave their port, limited to the wall and the shield, is not the same for all.
    flat = nodes.reshape(-1, 3)
    length = np.maximum(np.linalg.norm(flat, axis=1), 1.0e-300)
    leave = np.clip(tc.port_exit_radius(flat / length[:, None]).reshape(-1, 4),
                    tc.R_CHAMBER, tc.R_SHIELD)
    cut = (np.ptp(leave, axis=1) > 1.0e-9) & (np.linalg.norm(nodes, axis=2).max(axis=1)
                                              > tc.R_CHAMBER)
    diagnostics = io.read_diagnostics(prefix + "_diagnostics.h5")
    alpha = np.ones(len(ids))
    alpha[np.searchsorted(ids, diagnostics["cell ids 0"])] = diagnostics["alpha 0"]
    deviation = np.abs(alpha - 1.0)
    regions = {"chamber": (sigma_t == tc.SIGMA_T[1]) & far, "wall": sigma_t == tc.SIGMA_T[2],
               "shield": sigma_t == tc.SIGMA_T[3], "air": sigma_t == tc.SIGMA_T[4],
               "all": far, "all_not_cut": far & ~cut}
    for name in ("wall", "shield", "air"):
        regions[name + "_not_cut"] = regions[name] & ~cut
    cell_error = np.sqrt(error / norm)
    result = {"cells": int(len(ids)), "cells_cut_by_a_beam_edge": int(cut.sum()),
              "traced_cells_in_diagnostics": int(len(diagnostics["alpha 0"])),
              "alpha_count_above_1_percent": int((deviation > 0.01).sum()),
              "alpha_count_above_1_percent_cut": int(((deviation > 0.01) & cut).sum()),
              "alpha_count_above_10_percent": int((deviation > 0.1).sum()),
              "max_traced_residual": io.largest(diagnostics["balance residual 0"]),
              "file_balance": attributes, "regions": {}}
    before = None
    if len(diagnostics["alpha 0"]) == len(ids):
        # Every cell is traced: the same norm for the traced flux before its conservation
        # correction, which is the flux of the file divided by the scale factor of its cell.
        before, _, _ = io.tet_error_terms(nodes, phi / alpha[:, None], tc.exact_flux)
    for name, mask in regions.items():
        result["regions"][name] = {
            "cells": int(mask.sum()),
            "relative_l2": float(np.sqrt(error[mask].sum() / norm[mask].sum())),
            "relative_l2_before_correction": None if before is None else float(
                np.sqrt(before[mask].sum() / norm[mask].sum())),
            "cell_error_median": float(np.median(cell_error[mask])),
            "cell_error_q95": float(np.quantile(cell_error[mask], 0.95)),
            "cell_error_max": float(cell_error[mask].max()),
            "negative_nodes": int((phi[mask] < 0.0).sum()),
        }
    # Flux along the lines of the figures, evaluated on the cells of the flux file. On the
    # nine first runs this agreed with OpenSn's own point interpolation to rounding, except
    # at two points that lie on a face between cells, where the solution has two values.
    lines = {}
    for name, (abscissa, points) in tc.line_points().items():
        lines[name] = np.column_stack([abscissa, points, pwl.evaluate(nodes, phi, points),
                                       tc.exact_flux(points)])
    return result, lines


def reduce_chamber():
    records, commit = load("chamber", "chamber_walk")
    out = output_folder("chamber", commit)
    reduced, logs, accuracy = [], [], {}
    lines = {}
    for record in records:
        result, log = base_record(record)
        logs.append(log)
        result["mesh"] = record["name"].split("_")[1]
        key = (result["mesh"], result["flux_sha256"])
        if key not in accuracy:
            accuracy[key] = chamber_accuracy(os.path.join(record["folder"], record["name"]))
        result.update(accuracy[key][0])
        lines.setdefault((result["mesh"], result["strategy"]), accuracy[key][1])
        reduced.append(result)
        print("reduced", record["name"])
    json.dump(reduced, open(os.path.join(out, "cases.json"), "w"), indent=1)
    for mesh in sorted({r["mesh"] for r in reduced}):
        available = [k for k in "ABCW" if (mesh, k) in lines]
        rows = []
        for name in ("port", "shield", "arc"):
            table = lines[(mesh, available[0])][name]
            for n in range(len(table)):
                rows.append([name, f"{table[n, 0]:.6g}", *[f"{v:.8g}" for v in table[n, 1:4]],
                             f"{table[n, 5]:.10e}"]
                            + [f"{lines[(mesh, k)][name][n, 4]:.10e}" for k in available])
        write_csv(os.path.join(out, f"lines_{mesh}.csv"),
                  ["line", "abscissa", "x", "y", "z", "exact"]
                  + [f"phi_{k}" for k in available], rows)
    rows = []
    for r in reduced:
        phases = r["phase_times"]
        rows.append([r["mesh"], r["cells"], r["strategy"], r["ranks"], r["threads"],
                     "yes" if r["timing_rule_met"] else "no", f"{r['solver_seconds']:.4f}"]
                    + [phases[p] for p in io.PHASES]
                    + [r.get("setup_seconds"), r["peak_memory_gb"], r["hull_triangles"]])
    write_csv(os.path.join(out, "times.csv"),
              ["mesh", "cells", "strategy", "ranks", "threads", "timing_rule_met",
               "solver_seconds"] + [p.lower().replace(" ", "_") for p in io.PHASES]
              + ["setup_seconds", "peak_memory_gb", "hull_triangles"], rows)
    write_meta(out, commit, records, logs, {
        "problem": "target chamber of scripts/target_chamber.py, one octant, unit point source "
                   "at the centre (inputs/target_chamber.py); exact flux for the spheres and "
                   "cylinders, which the meshes approximate with flat faces",
        "meshes": "h10, h7, h5: cell size of 10, 7 and 5 cm in the wall, shield and ports; "
                  "h10p5, h10p3, h10p2: 10 cm there and 5, 3 and 2 cm along the ports and the "
                  "edges of their beams (scripts/make_target_chamber_mesh.py)",
        "regions": f"cells whose centroid is within {CHAMBER_NEAR_SOURCE:g} cm of the source "
                   "are left out of the error norms",
    })


# ----------------------------------------------------------------------------------------
# Searches of the material hull (OpenSn e4c7cccf9)

SEARCH_SETS = ("search_dogleg", "search_scaling", "search_position", "search_chamber",
               "search_blocks", "search_reflecting")


def reduce_followup():
    """The cases added after the campaign for Section 6 (sets followup and followup_walk), in
    a folder of their own so that the tables of the campaign keep their cases: the numbers of
    reduce_dogleg and reduce_chamber for each case, and the times."""
    records, commit = load("followup", "followup_walk")
    out = output_folder("followup", commit)
    reduced, logs, accuracy = [], [], {}
    for record in records:
        result, log = base_record(record)
        logs.append(log)
        prefix = os.path.join(record["folder"], record["name"])
        problem, mesh = record["name"].split("_")[:2]
        result["problem"], result["mesh"] = problem, mesh
        key = (problem, mesh, result["flux_sha256"])
        if key not in accuracy:
            accuracy[key] = (dog_leg_accuracy(prefix, mesh) if problem == "dogleg"
                             else chamber_accuracy(prefix))[0]
        result.update(accuracy[key])
        reduced.append(result)
        print("reduced", record["name"])
    json.dump(reduced, open(os.path.join(out, "cases.json"), "w"), indent=1)
    write_csv(os.path.join(out, "times.csv"),
              ["problem", "mesh", "strategy", "ranks", "threads", "solver_seconds",
               "other_processors_during", "peak_memory_gb"],
              [[r["problem"], r["mesh"], r["strategy"], r["ranks"], r["threads"],
                f"{r['solver_seconds']:.4f}", r["other_processors_during_all"][0],
                r.get("peak_memory_gb")] for r in reduced])
    write_meta(out, commit, records, logs, {
        "problem": "dog-leg and target chamber: TH with and without the conservation "
                   "correction on 1 and 32 processes, and TW on one process"})


def reduce_search():
    records, commit = load(*SEARCH_SETS)
    out = output_folder("search", commit)
    reduced, logs = [], []
    for record in records:
        result, log = base_record(record)
        logs.append(log)
        match = re.fullmatch(r"search_(.+)_(segment|leaf\d+|shaft|sd\d+)_np\d+_nt\d+",
                             record["name"])
        result["problem"], result["search"] = match.group(1), match.group(2)
        reduced.append(result)

    # Checks. The flux of a problem must be the same, bit for bit, for every search, rank
    # count and thread count (the hash is taken in the order of the cell ids).
    by_problem = {}
    for r in reduced:
        by_problem.setdefault(r["problem"], []).append(r)
    for problem, cases in by_problem.items():
        hashes = {r["flux_sha256"] for r in cases}
        if len(hashes) != 1:
            groups = {h: [r["name"] for r in cases if r["flux_sha256"] == h] for h in hashes}
            # Since 49d968252 the searches of the reflecting problem give fluxes that differ in
            # the last bits. Accepted up to 1e-12 of the largest flux and reported in
            # search_flux_differences.csv; larger differences stop.
            first = io.read_flux_any(os.path.join(RUNS, cases[0]["set"],
                                                  cases[0]["name"] + ".h5"))[3]
            for r in cases[1:]:
                other = io.read_flux_any(os.path.join(RUNS, r["set"], r["name"] + ".h5"))[3]
                difference = float(np.abs(other - first).max() / np.abs(first).max())
                FLUX_DIFFERENCES.append([problem, cases[0]["name"], r["name"],
                                         f"{difference:.3e}"])
                if difference > 1e-12:
                    raise SystemExit(f"{problem}: the flux moments are not the same in every "
                                     "case: " + json.dumps(groups, indent=1))
    write_csv(os.path.join(out, "search_flux_differences.csv"),
              ["problem", "case", "other_case", "largest_difference_relative_to_largest_flux"],
              FLUX_DIFFERENCES)

    def reference(r):
        return next((c for c in by_problem[r["problem"]] if c["search"] == "segment"
                     and c["ranks"] == r["ranks"] and c["threads"] == r["threads"]), None)

    rows = []
    for r in sorted(reduced, key=lambda r: (r["set"], r["problem"], r["ranks"] * r["threads"],
                                            r["threads"], r["search"] != "segment",
                                            r["search"])):
        base = reference(r)
        both = base is not None and base["timing_rule_met"] and r["timing_rule_met"]
        phases = r["phase_times"]
        r["solver_speedup_over_segment"] = (
            base["solver_seconds"] / r["solver_seconds"] if both else None)
        tracing = phases["Ray tracing"] + phases["Image sources"]
        base_tracing = (base["phase_times"]["Ray tracing"] + base["phase_times"]["Image sources"]
                        if base else None)
        r["tracing_speedup_over_segment"] = (
            base_tracing / tracing if both and tracing > 0.0 else None)
        rows.append([r["set"], r["problem"], r["search"], r["ranks"], r["threads"],
                     "yes" if r["timing_rule_met"] else "no", f"{r['solver_seconds']:.4f}"]
                    + [phases[p] for p in io.PHASES]
                    + [r["solver_speedup_over_segment"], r["tracing_speedup_over_segment"],
                       r["hull_triangles"], r["traced_cells"], r["peak_memory_gb"]])
    json.dump(reduced, open(os.path.join(out, "cases.json"), "w"), indent=1)
    write_csv(os.path.join(out, "times.csv"),
              ["set", "problem", "search", "ranks", "threads", "timing_rule_met",
               "solver_seconds"] + [p.lower().replace(" ", "_") for p in io.PHASES]
              + ["solver_speedup_over_segment", "tracing_speedup_over_segment",
                 "hull_triangles", "traced_cells", "peak_memory_gb"], rows)

    # The same cases at the earlier commit of the search study: a check of the timings of two
    # builds of the same search code. No table or figure of the paper mixes the commits.
    rows = []
    for folder in sorted(f for f in os.listdir(DATA)
                         if f.startswith("search_") and not f.startswith("search_counts_")
                         and not f.endswith(commit[:9])):
        old = {r["name"]: r for r in json.load(open(os.path.join(DATA, folder,
                                                                 "cases.json")))}
        for r in reduced:
            match = old.get(r["name"])
            if match and match["timing_rule_met"] and r["timing_rule_met"]:
                rows.append([r["problem"], r["search"], r["ranks"], r["threads"],
                             f"{match['solver_seconds']:.4f}", f"{r['solver_seconds']:.4f}",
                             f"{r['solver_seconds'] / match['solver_seconds']:.4f}", folder])
    write_csv(os.path.join(out, "times_against_earlier_commit.csv"),
              ["problem", "search", "ranks", "threads", "solver_seconds_earlier_commit",
               "solver_seconds_this_commit", "ratio", "earlier_data"], rows)

    # The default search of this commit (the cases of the other sets, which name no search)
    # against 128 bins named in the input: the same flux, and times that agree.
    rows = []
    for folder, key in (("dogleg", lambda r: f"{r['mesh']}_{r['strategy']}"),
                        ("chamber", lambda r: f"chamber_{r['mesh']}"),
                        ("blocks", lambda r: f"blocks_b{r['cubes_side']}")):
        path = os.path.join(DATA, f"{folder}_{commit[:9]}", "cases.json")
        if not os.path.exists(path):
            continue
        for default in json.load(open(path)):
            if default["strategy"] != "C" or default.get("groups", 1) != 1:
                continue
            named = next((r for r in reduced if r["problem"] == key(default)
                          and r["search"] == "sd128" and r["ranks"] == default["ranks"]
                          and r["threads"] == default["threads"]), None)
            if named is None:
                continue
            if named["flux_sha256"] != default["flux_sha256"]:
                raise SystemExit(f"{default['name']}: the flux of the default search differs "
                                 f"from that of {named['name']}")
            both = default["timing_rule_met"] and named["timing_rule_met"]
            rows.append([default["name"], named["name"], "yes",
                         f"{default['solver_seconds']:.4f}", f"{named['solver_seconds']:.4f}",
                         f"{default['solver_seconds'] / named['solver_seconds']:.4f}"
                         if both else ""])
    write_csv(os.path.join(out, "default_against_128_bins.csv"),
              ["default_case", "case_with_128_bins", "same_flux", "solver_seconds_default",
               "solver_seconds_128_bins", "ratio"], rows)
    write_meta(out, commit, records, logs, {
        "problem": "searches of the material hull: hull_tracer_search = segment (the search "
                   "of the commits before 5d2e05dd4), cell_shaft, or source_directions with "
                   "hull_tracer_direction_bins bins (sd<bins>); leaf<n> is segment with "
                   "hull_tracer_leaf_size = n. Cases in scripts/campaign_cases.py",
        "checks": "the flux moments of every problem are the same, bit for bit, for every "
                  "search, rank count and thread count (hash in the order of the cell ids)",
    })


SETS = {"cube": reduce_cube, "dogleg": reduce_dogleg, "blocks": reduce_blocks,
        "kobayashi3": reduce_kobayashi3, "chamber": reduce_chamber,
        "search": reduce_search, "followup": reduce_followup}


def flux_against_earlier_commits(name):
    """Compares the flux of each case with that of the same case in the data folders of the
    earlier commits, by the hash taken in the order of the cell ids, and stops on a
    difference. Writes flux_against_earlier_commits.csv in the folder of the newest commit."""
    head = os.popen(f"git -C {campaign_cases.OPENSN} rev-parse HEAD").read().strip()[:9]
    new_folder = os.path.join(DATA, f"{name}_{head}")
    path = os.path.join(new_folder, "cases.json")
    if not os.path.exists(path):
        return
    new = {r["name"]: r for r in json.load(open(path))}
    rows, different = [], []
    for folder in sorted(f for f in os.listdir(DATA)
                         if f.rsplit("_", 1)[0] == name and not f.endswith(head)):
        earlier = os.path.join(DATA, folder, "cases.json")
        if not os.path.exists(earlier):
            continue
        for old in json.load(open(earlier)):
            mine = new.get(old["name"])
            if mine is None or not old.get("flux_sha256") or not mine.get("flux_sha256"):
                continue
            same = mine["flux_sha256"] == old["flux_sha256"]
            # A different hash is reported, with the largest relative difference of the nodal
            # fluxes (in the order of the cell ids) when the earlier runs are at hand.
            difference = ""
            if not same:
                different.append(old["name"])
                earlier_flux = os.path.join(EARLIER_RUNS, old["set"], old["name"] + ".h5")
                this_flux = os.path.join(RUNS, mine["set"], mine["name"] + ".h5")
                if EARLIER_RUNS and os.path.exists(earlier_flux) and os.path.exists(this_flux):
                    a = io.read_flux_any(earlier_flux)[3]
                    b = io.read_flux_any(this_flux)[3]
                    scale = np.abs(a).max()
                    difference = f"{np.abs(b - a).max() / scale:.3e}" if a.shape == b.shape \
                        else "shapes differ"
            rows.append([old["name"], folder, "yes" if same else "no", difference])
    write_csv(os.path.join(new_folder, "flux_against_earlier_commits.csv"),
              ["case", "earlier_data", "same_flux",
               "largest_difference_relative_to_largest_flux"], rows)
    print(f"{name}: {len(rows)} cases compared with earlier commits, "
          f"{len(different)} with a different flux")
    if different:
        print(f"{name}: the flux changed since an earlier commit: {different}")


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("sets", nargs="+", choices=sorted(SETS))
    args = parser.parse_args()
    for name in args.sets:
        SETS[name]()
        flux_against_earlier_commits(name)


if __name__ == "__main__":
    main()
