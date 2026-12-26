#!/usr/bin/env python3
"""Reduced data of the manuscript session's questions of 2026-12-08 and 2026-12-09 (OpenSn
49d968252), written to data/diagnostics_49d968252/ and data/dogleg_49d968252/agreement.csv.

Raw runs (not tracked), all at 49d968252:
  Q  = ~/repo/hull-upstream-gates/manuscript_q/          (run_queue.sh, followup/run_*.sh)
       q1/      T3r and chamber h5p2, 32 processes, U and C, 3 repetitions, diagnostic build
       q2/      mesh-only peak memory, T3 and T3r (mesh_only.py)
       q3/      chamber h10, h5, h10p2, C, 16 processes, hull_tracer_statistics=True
       q4c/     Kobayashi T3, 8 point sources, TH, SH, SW, diagnostic build
       q6/      Kobayashi T3, volumetric source, far directions 8x16 and 4x8
       followup/mem/  mesh-only peak memory, chamber h7 and h5p2 (mesh_only_chamber.py)
       followup/sw/   Kobayashi T3, 8 point sources, SW, diagnostics file (cell balances)
  P  = ~/repo/hull-upstream-gates/paper_runs/paper_update_49d968252_oneapi/ (the timing campaign)
  K  = ~/repo/hull-paper-update/kobayashi/runs/real/ (Kobayashi production)
The diagnostic build is 49d968252 with log-only lines ("DIAG ..."; ~/repo/opensn-hull-diag).

Usage: python3 scripts/update_49d968252/reduce_manuscript_questions.py
"""
import csv
import glob
import itertools
import json
import os
import re
import sys

import h5py
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
REPO = os.path.dirname(os.path.dirname(HERE))
sys.path.insert(0, os.path.dirname(HERE))
import campaign_io as io  # noqa: E402
import target_chamber as tc  # noqa: E402

HOME = os.path.expanduser("~")
Q = f"{HOME}/repo/hull-upstream-gates/manuscript_q"
P = f"{HOME}/repo/hull-upstream-gates/paper_runs/paper_update_49d968252_oneapi"
K = f"{HOME}/repo/hull-paper-update/kobayashi/runs/real"
OUT = os.path.join(REPO, "data", "diagnostics_49d968252")
DOGLEG = os.path.join(REPO, "data", "dogleg_49d968252")


def write_csv(name, header, rows, folder=OUT):
    path = os.path.join(folder, name)
    with open(path, "w", newline="") as file:
        writer = csv.writer(file)
        writer.writerow(header)
        writer.writerows(rows)
    print("wrote", os.path.relpath(path, REPO))


def grep(path, pattern, group=1, convert=float):
    match = re.search(pattern, open(path).read(), re.M)
    return convert(match.group(group)) if match else None


def phases(path):
    return io.read_log(path)["phase_times"]


def solver_seconds(path):
    return grep(path, r"^SolverExecuteSeconds=([0-9.eE+-]+)")


def peak(path):
    return grep(path, r"Total peak host memory usage: ([0-9.]+) GB")


def hull_memory(path):
    match = re.search(r"Material hull memory on each rank \(MB\): hull ([0-9.]+), tracer "
                      r"([0-9.]+), largest direction grid ([0-9.]+)", open(path).read())
    return [float(v) for v in match.groups()] if match else [None, None, None]


# ---------------------------------------------------------------------------------------------
def load():
    """Ray tracing, correction and cells of every rank (diagnostic build)."""
    summary, ranks, check = [], [], []
    for case in ("T3r_U", "T3r_C", "chamber_h5p2_U", "chamber_h5p2_C"):
        for rep in range(3):
            path = f"{Q}/q1/{case}_np32_rep{rep}.log"
            text = open(path).read()
            per = [tuple(map(float, m)) for m in re.findall(
                r"DIAG rank (\d+) cells (\d+) ray tracing ([0-9.]+) correction ([0-9.]+)", text)]
            per = np.array(per)
            for r in per:
                ranks.append([case, rep, int(r[0]), int(r[1]), f"{r[2]:.6f}", f"{r[3]:.6f}"])
            tracing, correction, cells = per[:, 2], per[:, 3], per[:, 1]
            both = tracing + correction
            t = phases(path)
            solver = solver_seconds(path)
            others = sum(v or 0.0 for k, v in t.items()
                         if k not in ("Ray tracing", "Conservation correction"))
            summary.append([case, 32, rep, f"{solver:.4f}",
                            f"{tracing.min():.4f}", f"{tracing.mean():.4f}", f"{tracing.max():.4f}",
                            f"{tracing[0]:.4f}", f"{correction.min():.4f}",
                            f"{correction.mean():.4f}", f"{correction.max():.4f}",
                            f"{correction[0]:.4f}", int(cells.min()), f"{cells.mean():.1f}",
                            int(cells.max()), int(cells[0])])
            derived = solver - others
            check.append([case, 32, rep, f"{solver:.4f}", f"{others:.4f}", f"{derived:.4f}",
                          f"{both.max():.4f}", f"{derived / both.max():.4f}"])
    write_csv("load.csv", ["case", "processes", "repetition", "solver_seconds",
                           "tracing_min", "tracing_mean", "tracing_max", "tracing_rank0",
                           "correction_min", "correction_mean", "correction_max",
                           "correction_rank0", "cells_min", "cells_mean", "cells_max",
                           "cells_rank0"], summary)
    write_csv("load_ranks.csv", ["case", "repetition", "rank", "cells", "tracing_seconds",
                                 "correction_seconds"], ranks)
    write_csv("derived_check.csv",
              ["case", "processes", "repetition", "solver_seconds",
               "other_phases_rank0_seconds", "solver_minus_other_phases",
               "max_over_ranks_of_tracing_plus_correction", "ratio"], check)


# ---------------------------------------------------------------------------------------------
def memory():
    """Peak memory of reading the mesh alone against the full runs; hull memory per process."""
    rows = []
    full = {
        ("T3", 1): f"{P}/scaling/dogleg_T3_C_np1_nt1.rep0.log",
        ("T3", 32): f"{P}/scaling/dogleg_T3_C_np32_nt1.rep0.log",
        ("T3", 64): f"{P}/scaling/dogleg_T3_C_np64_nt1.rep0.log",
        ("T3r", 1): f"{P}/scaling_large/dogleg_T3r_C_np1_nt1.rep0.log",
        ("T3r", 32): f"{P}/scaling_large/dogleg_T3r_C_np32_nt1.rep0.log",
        ("T3r", 64): f"{P}/scaling_large/dogleg_T3r_C_np64_nt1.rep0.log",
        ("chamber_h7", 1): f"{P}/chamber/chamber_h7_C_np1_nt1.rep0.log",
        ("chamber_h7", 16): f"{P}/chamber/chamber_h7_C_np16_nt1.rep0.log",
        ("chamber_h7", 32): f"{P}/chamber/chamber_h7_C_np32_nt1.rep0.log",
        ("chamber_h5p2", 1): f"{P}/chamber/chamber_h5p2_C_np1_nt1.rep0.log",
        ("chamber_h5p2", 16): f"{P}/chamber/chamber_h5p2_C_np16_nt1.rep0.log",
        ("chamber_h5p2", 32): f"{P}/chamber/chamber_h5p2_C_np32_nt1.rep0.log",
    }
    mesh_only = {
        ("T3", n): f"{Q}/q2/mesh_only_T3_np{n}.log" for n in (1, 32, 64)} | {
        ("T3r", n): f"{Q}/q2/mesh_only_T3r_np{n}.log" for n in (1, 32, 64)} | {
        (f"chamber_{h}", n): f"{Q}/followup/mem/mesh_only_{h}_np{n}.log"
        for h in ("h7", "h5p2") for n in (1, 16, 32)}
    for (mesh, n), path in full.items():
        for candidate in (path, path.replace("scaling/", "dogleg/"),
                          path.replace("scaling_large/", "dogleg/")):
            if os.path.exists(candidate):
                path = candidate
                break
        only = mesh_only.get((mesh, n))
        a = peak(path) if os.path.exists(path) else None
        b = peak(only) if only and os.path.exists(only) else None
        hull, tracer, grid = hull_memory(path) if os.path.exists(path) else [None] * 3
        rows.append([mesh, n, "" if b is None else f"{b:.4f}", "" if a is None else f"{a:.4f}",
                     "" if a is None or b is None else f"{a - b:.4f}",
                     "" if b is None else f"{b / n:.4f}", hull, tracer, grid,
                     "" if hull is None else f"{hull + tracer + grid:.1f}",
                     os.path.relpath(path, HOME),
                     "" if only is None else os.path.relpath(only, HOME)])
    write_csv("memory.csv", ["mesh", "processes", "mesh_only_peak_gb", "full_run_peak_gb",
                             "difference_gb", "mesh_only_peak_per_process_gb", "hull_mb",
                             "bvh_mb", "largest_direction_table_mb", "hull_total_mb_per_process",
                             "full_run_log", "mesh_only_log"], rows)


# ---------------------------------------------------------------------------------------------
def chamber_cells(h):
    f = h5py.File(f"{Q}/q3/chamber_{h}_C_np16_stats.h5")
    ids = f["cell ids"][:]
    xyz = np.stack([f["nodes x"][:], f["nodes y"][:], f["nodes z"][:]], 1).reshape(-1, 4, 3)
    sig = f["cell sigma_t"][:]
    c = xyz.mean(1)
    a, b, d = xyz[:, 1] - xyz[:, 0], xyz[:, 2] - xyz[:, 0], xyz[:, 3] - xyz[:, 0]
    vol = np.abs(np.einsum("ij,ij->i", a, np.cross(b, d))) / 6.0
    g = h5py.File(f"{Q}/q3/chamber_{h}_C_np16_stats_diagnostics.h5")
    gid = g["hull tracer cell ids"][:]
    order = np.argsort(gid)
    sel = order[np.searchsorted(gid[order], ids)]
    assert np.all(gid[sel] == ids)
    s = {k: g[f"hull tracer cell {k}"][:][sel].astype(float) for k in
         ("paths", "box tests", "triangle tests", "crossings", "search time")}
    r = np.linalg.norm(c, axis=1)
    axes, radii = tc.ports()
    u = c / r[:, None]
    cos = np.clip(u @ axes.T, -1.0, 1.0)
    sine = np.sqrt(1.0 - cos ** 2)
    with np.errstate(divide="ignore"):
        exit_radius = np.where(cos > 0.0, radii / np.maximum(sine, 1e-300), 0.0).max(1)
    port_angle = (np.arccos(cos) / np.arcsin(radii / 500.0)).min(1)
    return dict(c=c, r=r, size=np.cbrt(6 * np.sqrt(2) * vol), sig=sig, exit=exit_radius,
                port_angle=port_angle, **s)


def direction_bins(c, n=128):
    """Bin of the direction of c in the direction table (DirectionGridTracer::Trace)."""
    a = np.abs(c)
    axis = a.argmax(1)
    i = np.arange(len(c))
    face = 2 * axis + (c[i, axis] < 0)
    u = c[i, (axis + 1) % 3] / a[i, axis]
    v = c[i, (axis + 2) % 3] / a[i, axis]
    bu = np.clip(np.floor(0.5 * (u + 1) * n), 0, n - 1).astype(int)
    bv = np.clip(np.floor(0.5 * (v + 1) * n), 0, n - 1).astype(int)
    return (face * n + bv) * n + bu


def chamber_counts():
    """Tests per path of the search by direction (n = 128) on the chamber, by region."""
    meshes = ("h10", "h5", "h10p2")
    data = {h: chamber_cells(h) for h in meshes}
    rows = []
    for h, d in data.items():
        log = f"{Q}/q3/chamber_{h}_C_np16_stats.log"
        search = grep(log, r'Material hull: search "([a-z_]+)" with', convert=str)
        bins = grep(log, r'search "[a-z_]+" with (\d+) bins', convert=int)
        p = d["paths"].sum()
        rows.append([h, len(d["r"]), search, bins, int(p), f"{p / len(d['r']):.2f}",
                     f"{d['box tests'].sum() / p:.2f}", f"{d['triangle tests'].sum() / p:.3f}",
                     f"{d['crossings'].sum() / p:.3f}", f"{1e9 * d['search time'].sum() / p:.0f}",
                     f"{d['search time'].sum():.2f}", f"{solver_seconds(log):.3f}"])
    write_csv("chamber_counts.csv",
              ["mesh", "cells", "search", "bins_per_side", "paths", "paths_per_cell",
               "rectangle_tests_per_path", "triangle_tests_per_path", "crossings_per_path",
               "search_ns_per_path", "search_seconds_summed_over_processes", "solver_seconds"],
              rows)

    def region_rows(name, key, edges, labels=None, mask=None):
        out = []
        for i, (lo, hi) in enumerate(zip(edges[:-1], edges[1:])):
            label = labels[i] if labels else f"{lo:g}-{hi:g}"
            for h, d in data.items():
                m = (d[key] >= lo) & (d[key] < hi)
                if mask is not None:
                    m &= mask(d)
                p = d["paths"][m].sum()
                out.append([name, label, h, int(m.sum()), int(p),
                            f"{p / m.sum():.1f}" if m.any() else "",
                            f"{d['box tests'][m].sum() / p:.2f}" if p else "",
                            f"{d['triangle tests'][m].sum() / p:.3f}" if p else "",
                            f"{d['crossings'][m].sum() / p:.3f}" if p else "",
                            f"{1e9 * d['search time'][m].sum() / p:.0f}" if p else "",
                            f"{d['box tests'][m].sum() / d['box tests'].sum():.4f}"])
        return out

    rows = []
    rows += region_rows("cell size (cm), edge of the regular tetrahedron of the same volume",
                        "size", [0, 1, 2, 3, 5, 7, 10, 15, 100])
    rows += region_rows("distance of the centroid from the source (cm)", "r",
                        [0, 50, 100, 200, 300, 400, 500, 600, 2000])
    rows += region_rows("sigma_t (1/cm)", "sig", [-1, 1e-6, 1e-3, 0.11, 0.2],
                        ["0 (chamber and ports)", "1e-4 (air)", "0.10 (wall)", "0.12 (shield)"])
    rows += region_rows(
        "beyond the shield (r > 550 cm): radius (cm) where the path to the source leaves the "
        "nearest port", "exit", [0, 499, 500, 510, 530, 550, 551, 1e9],
        ["< 499 (crosses the wall and the shield)", "499-500", "500-510 (leaves in the wall)",
         "510-530", "530-550 (leaves in the shield)", "550-551", "> 551 (in the beam)"],
        mask=lambda d: d["r"] > 550)
    write_csv("chamber_counts_by_region.csv",
              ["grouping", "group", "mesh", "cells", "paths", "paths_per_cell",
               "rectangle_tests_per_path", "triangle_tests_per_path", "crossings_per_path",
               "search_ns_per_path", "share_of_rectangle_tests"], rows)

    # Entries of the bins in the directions of the ports. A cell beyond the shield (r > 560 cm)
    # scans every entry of its bin closer than itself: its rectangle tests per path are the
    # length of the bin's list, up to the shield. Per bin: tests / paths of its cells.
    rows = []
    edges = [0, 0.8, 0.95, 1.05, 1.15, 1.3, 2, 4, 1e9]
    for h, d in data.items():
        m = d["r"] > 560
        b = direction_bins(d["c"][m])
        ub, inv = np.unique(b, return_inverse=True)
        per_bin = np.bincount(inv, d["box tests"][m]) / np.bincount(inv, d["paths"][m])
        angle = np.bincount(inv, d["port_angle"][m]) / np.bincount(inv)
        cells_in = np.bincount(inv)
        for lo, hi in zip(edges[:-1], edges[1:]):
            s = (angle >= lo) & (angle < hi)
            rows.append([h, f"{lo:g}-{hi:g}" if hi < 1e8 else f">{lo:g}", int(s.sum()),
                         int(cells_in[s].sum()),
                         f"{per_bin[s].mean():.1f}" if s.any() else "",
                         f"{np.median(per_bin[s]):.1f}" if s.any() else "",
                         f"{per_bin[s].max():.0f}" if s.any() else ""])
    write_csv("chamber_bins_by_port.csv",
              ["mesh", "angle_to_nearest_port_axis_over_port_angular_radius", "bins",
               "cells_beyond_560_cm", "entries_per_path_mean_over_bins",
               "entries_per_path_median", "entries_per_path_max"], rows)


# ---------------------------------------------------------------------------------------------
def kobayashi_balance():
    rows = []
    keys = ["physical removal", "physical vacuum outflow", "image removal",
            "image vacuum outflow", "physical leakage through reflecting planes \\(derived\\)",
            "brought back by the images", "leakage minus brought back"]
    for variant in ("TH", "SH", "SW"):
        path = f"{Q}/q4c/k3r_T3_n2_{variant}.log"
        values = [grep(path, rf"DIAG {k} = ([0-9.eE+-]+)") for k in keys]
        production = grep(path, r"Production rate\s+= ([0-9.eE+-]+)")
        rows.append([variant, f"{production:.9e}"] + [f"{v:.9e}" for v in values])
    sw = f"{Q}/followup/sw/k3r_T3_n2_SW_diag_diagnostics.h5"
    if os.path.exists(sw):
        with h5py.File(sw) as f:
            bulk = [f[k][:] for k in f if k.startswith("bulk balance residual")]
            traced = [f[k][:] for k in f if k.startswith("balance residual")]
        largest_bulk = max(float(b.max()) for b in bulk if b.size)
        largest_traced = max(float(b.max()) for b in traced if b.size)
        rows.append(["SW, largest cell balance residual of the physical sources (relative to "
                     "the inflow), bulk cells / near-source cells", "",
                     f"{largest_bulk:.3e}", f"{largest_traced:.3e}", "", "", "", "", ""])
    write_csv("kobayashi3_balance.csv",
              ["variant", "production", "physical_removal", "physical_vacuum_outflow",
               "image_removal", "image_vacuum_outflow",
               "physical_leakage_through_reflecting_planes_derived",
               "brought_back_by_the_images", "leakage_minus_brought_back"], rows)


# ---------------------------------------------------------------------------------------------
def agreement():
    """Two columns added to agreement.csv: largest absolute nodal difference over the largest
    flux, and largest relative difference over the nodes above 1e-6 of the largest flux."""
    path = os.path.join(DOGLEG, "agreement.csv")
    rows = list(csv.reader(open(path)))
    header = rows[0][:5] + ["max_abs_difference_over_max_flux",
                            "max_relative_difference_above_1e-6_of_max"]
    out = [header]

    def find(mesh, strategy):
        files = sorted(glob.glob(f"{P}/*/dogleg_{mesh}_{strategy}_np*_nt*.h5"))
        files = [f for f in files if not f.endswith("_diagnostics.h5")]
        files.sort(key=lambda f: (not f.endswith("_np1_nt1.h5"), f))
        return files[0] if files else None

    for row in rows[1:]:
        row = row[:5]
        if row[2]:
            a = find(row[0], row[1].split()[-1])
            b = find(row[0], row[2].split()[-1])
            fa = io.read_flux_any(a)[3][:, 0]
            fb = io.read_flux_any(b)[3][:, 0]
            top = np.abs(fb).max()
            big = np.abs(fb) > 1e-6 * top
            rel = np.abs(fa - fb)[big] / np.abs(fb)[big]
            check = np.max(np.abs(fa - fb) / np.maximum(np.abs(fb), 1e-300))
            assert f"{check:.3e}" == row[4], (row, check)
            row += [f"{np.abs(fa - fb).max() / top:.3e}", f"{rel.max():.3e}"]
        else:
            row += ["", ""]
        out.append(row)
    with open(path, "w", newline="") as file:
        csv.writer(file).writerows(out)
    print("wrote", os.path.relpath(path, REPO))


# ---------------------------------------------------------------------------------------------
def volumetric():
    """Kobayashi T3 with the volumetric source: directions, errors and time; near and far points."""
    rows = []
    cases = [("32x64x16x32", f"{K}/T3/k3r_T3_TV.log", f"{K}/T3/k3r_T3_TV_case_i.json")] + [
        (d, f"{Q}/q6/T3/k3r_T3_TV_{d}.log", f"{Q}/q6/T3/k3r_T3_TV_{d}_case_i.json")
        for d in ("32x64x8x16", "32x64x4x8")]
    tables = {"32x64x16x32": f"{REPO}/data/kobayashi3_real_49d968252/case_i.md",
              "32x64x8x16": f"{Q}/q6/cmp_32x64x8x16/tables/case_i.md",
              "32x64x4x8": f"{Q}/q6/cmp_32x64x4x8/tables/case_i.md"}
    for directions, log, _ in cases:
        line = next(l for l in open(tables[directions]) if l.startswith("| T3 | 0 | TV |"))
        cells = [c.strip() for c in line.strip().strip("|").split("|")]
        volumetric_seconds = grep(log, r"Volumetric sources\s+= ([0-9.]+)")
        rows.append([directions, *cells[3:12], f"{volumetric_seconds:.1f}",
                     f"{solver_seconds(log):.1f}", os.path.relpath(log, HOME)])
    write_csv("volumetric_directions.csv",
              ["directions_near_polar_x_azimuthal_far_polar_x_azimuthal",
               "max_abs_rel_vs_table4_percent", "mean_abs_rel_percent", "point_5_5_5_percent",
               "max_abs_rel_vs_point_sources", "centreline_max_abs_rel_percent",
               "boxes_max_abs_rel_percent", "boxes_mean_abs_rel_percent",
               "source_box_cells_percent", "balance", "volumetric_phase_seconds",
               "solver_seconds", "log"], rows)

    # Near and far quadrature points (VolumetricDirections in uncollided_problem.cc: a point uses
    # the near directions within 1.25 radii of the centre of the bounding sphere). The points
    # are counted at the centroids of the 12 side tetrahedra of each cell, 11 points each; the
    # partition is read from the order of the cells in the flux file (each rank writes its own
    # cells in increasing id).
    log = f"{K}/T3/k3r_T3_TV.log"
    radius = grep(log, r"bounding sphere of radius ([0-9.]+)")
    with h5py.File(f"{K}/T3/k3r_T3_TV.h5") as f:
        ids = f["cell ids"][:]
        x = np.stack([f["nodes x"][:], f["nodes y"][:], f["nodes z"][:]], 1).reshape(-1, 4, 3)
    rank = np.concatenate([[0], np.cumsum(np.diff(ids.astype(np.int64)) < 0)])
    centroid = x.mean(1)
    near = np.zeros(len(ids))
    for face in itertools.combinations(range(4), 3):
        face_centroid = x[:, list(face)].mean(1)
        for a, b in itertools.combinations(face, 2):
            side = (x[:, a] + x[:, b] + face_centroid + centroid) / 4.0
            near += 11 * (np.linalg.norm(side, axis=1) <= 1.25 * radius)
    total = 132.0
    rows = []
    for r in range(rank.max() + 1):
        m = rank == r
        n_near = near[m].sum()
        n_far = total * m.sum() - n_near
        rows.append([r, int(m.sum()), int((near[m] > 0).sum()), int((near[m] == total).sum()),
                     int(n_near), int(n_far), int(2048 * n_near), int(512 * n_far)])
    a = np.array(rows, dtype=float)
    rows.append(["all", int(a[:, 1].sum()), int(a[:, 2].sum()), int(a[:, 3].sum()),
                 int(a[:, 4].sum()), int(a[:, 5].sum()), int(a[:, 6].sum()), int(a[:, 7].sum())])
    write_csv("volumetric_near_far.csv",
              ["rank", "cells", "cells_with_a_near_point", "cells_all_near", "near_points",
               "far_points", "near_rays_at_most_32x64", "far_rays_16x32"], rows)
    json.dump({"bounding_sphere_radius_cm": radius, "near_distance_cm": 1.25 * radius,
               "volume_fraction_of_the_octant_sphere_in_the_domain":
                   (4.0 / 3.0 * np.pi * (1.25 * radius) ** 3 / 8.0) / (60.0 * 100.0 * 60.0)},
              open(os.path.join(OUT, "volumetric_near_far_meta.json"), "w"), indent=1)


def main():
    os.makedirs(OUT, exist_ok=True)
    load()
    memory()
    chamber_counts()
    kobayashi_balance()
    volumetric()
    agreement()


if __name__ == "__main__":
    main()
