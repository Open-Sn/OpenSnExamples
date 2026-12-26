#!/usr/bin/env python3
"""Study of the switch of the angular quadrature of the volumetric source: reduction of the
full-mesh runs of run_volumetric_threshold.sh (Kobayashi problem 3, case i, mesh T3).

Steps (python3 volumetric_study_reduce.py STEP ...), files in data/volumetric_threshold_49d968252/:
  accuracy   for each case, compare_kobayashi3_real.py (unchanged) on its folder; then
             cases.csv (inventory, times, memory, errors, balance, negative values, difference
             to the production run), accuracy_points.csv (the 21 points of Table 4)
  ranks      per_rank_seconds.csv (local time of each process in the projection),
             load_balance.csv (min, mean, max and their ratios, per case)
  counts     region_counts.csv, region_counts_per_rank.csv from the runs with statistics
  derived    rays_by_switching_factor.csv: directions, rays and tracing time for each switching
             factor, assembled from the counts by region of the runs A_stats (full sphere up to
             1.25 R) and D_stats (cone from R)
  workload   per_rank_workload.csv (points, rays and tracing time of each process by region,
             run A_stats), rays_per_process.csv (min, mean, max over the processes of the rays
             traced, for each switching factor, with and without the box test)
  shell      shell_reference.npz (reference flux at the quadrature points of the cells within
             1.6 R; 32 processes), shell_l2.csv (relative L2 error against it, by zone and case)
The production run is ~/repo/hull-paper-update/kobayashi/runs/real/T3/k3r_T3_TV.* (read only).
"""

import csv
import glob
import json
import math
import os
import re
import subprocess
import sys

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
REPO = os.path.dirname(os.path.dirname(HERE))
sys.path.insert(0, HERE)
sys.path.insert(0, os.path.join(REPO, "scripts"))
import volumetric_study_stats as stats  # noqa: E402

OUT = os.path.join(REPO, "data", "volumetric_threshold_49d968252")
RUNS = os.path.join(REPO, "runs", "volumetric_threshold")
PRODUCTION = os.path.expanduser("~/repo/hull-paper-update/kobayashi/runs/real")
PYTHON = sys.executable
R = 10.0 * math.sqrt(3.0) * (1.0 + 1.0e-9)
DESCRIPTION = {
    "A_alpha1.25": ("1.25", "32x64", "16x32", "none",
                    "timing; matched baseline of the study build"),
    "B_alpha1.10": ("1.10", "32x64", "16x32", "none", "timing"),
    "C_alpha1.05": ("1.05", "32x64", "16x32", "none", "timing"),
    "D_alpha1.00": ("1.00", "32x64", "16x32", "none", "timing"),
    "E_alpha1.25_box": ("1.25", "32x64", "16x32",
                        "rays that miss the box of the source left out", "timing"),
    "F_alpha1.00_box": ("1.00", "32x64", "16x32",
                        "rays that miss the box of the source left out", "timing"),
    "A_stats": ("1.25", "32x64", "16x32", "none", "statistics and point file; not a timing run"),
    "D_stats": ("1.00", "32x64", "16x32", "none", "statistics and point file; not a timing run"),
    "I_alpha1.25_box2": (
        "1.25", "32x64", "16x32",
        "rays that miss the box of the source left out; others stopped where they leave it",
        "timing"),
    "G_alpha1.25_np1_nt32": (
        "1.25", "32x64", "16x32", "none",
        "timing; one process with 32 threads; matched baseline of that layout"),
    "H_alpha1.25_box_np1_nt32": ("1.25", "32x64", "16x32",
                                 "rays that miss the box of the source left out",
                                 "timing; one process with 32 threads"),
}
BASELINE = {(32, 1): "A_alpha1.25", (1, 32): "G_alpha1.25_np1_nt32"}


def write(name, header, rows):
    os.makedirs(OUT, exist_ok=True)
    with open(os.path.join(OUT, name), "w", newline="") as file:
        writer = csv.writer(file, lineterminator="\n")
        writer.writerow(header)
        writer.writerows(rows)
    print("wrote", name, len(rows), "rows", flush=True)


def cases():
    found = []
    for line in open(os.path.join(RUNS, "runs.jsonl")):
        record = json.loads(line)
        if record["mesh"] == "T3" and record["rc"] == 0:
            found.append(record)
    return found


def read_flux(path):
    import h5py
    with h5py.File(path, "r") as file:
        ids = file["cell ids"][:]
        order = np.argsort(ids)
        phi = file["0,0"][:].reshape(len(ids), -1)[order]
        xyz = np.stack([file["nodes x"][:], file["nodes y"][:], file["nodes z"][:]], 1)
        return ids[order], xyz.reshape(len(ids), -1, 3)[order], phi, dict(file.attrs)


def accuracy():
    import compare_kobayashi3_real as c
    _, _, production, _ = read_flux(os.path.join(PRODUCTION, "T3", "k3r_T3_TV.h5"))
    rows, points, line_rows = [], [], []
    seconds = {r["case"]: r["solver_seconds"] for r in cases()}
    for record in cases():
        case = record["case"]
        folder = os.path.join(RUNS, case)
        compared = os.path.join(folder, "cmp")
        subprocess.run([PYTHON, "-I", os.path.join(HERE, "compare_kobayashi3_real.py"), "--runs",
                        folder, "--ps", os.path.join(PRODUCTION, "ps_reference.json"),
                        "--out", compared],
                       check=True, stdout=subprocess.DEVNULL)
        entry = json.load(open(os.path.join(compared, "summary.json")))["case_i"][0]
        data = json.load(open(os.path.join(folder, "T3", "k3r_T3_TV_case_i.json")))
        ids, nodes, phi, attributes = read_flux(os.path.join(folder, "T3", "k3r_T3_TV.h5"))
        log = open(os.path.join(folder, "T3", "k3r_T3_TV.log"), errors="replace").read()
        phase = float(re.search(r"Volumetric sources\s+= ([0-9.]+)", log).group(1))
        baseline = seconds.get(BASELINE[record["ranks"], record["threads"]])
        ratio = np.linalg.norm(nodes.mean(axis=1), axis=1) / R
        difference = np.abs(phi - production)
        relative = difference / np.abs(production)
        shell = (ratio > 1.0) & (ratio <= 1.25)
        negative = phi < 0.0
        lines = entry["lines_vs_integrator"]
        for name, v in lines.items():
            line_rows.append([case, name, f"{v['max_abs']:.6e}", f"{v['mean_abs']:.6e}",
                              f"{v['min']:+.6e}", f"{v['max']:+.6e}"])
        alpha, near, far, rejection, role = DESCRIPTION[case]
        rows.append([
            case, alpha, near, far, rejection, role, record["ranks"], record["threads"],
            record["environment"], f"{record['solver_seconds']:.3f}", f"{phase:.3f}",
            (f"{baseline / record['solver_seconds']:.4f}"
             if baseline and "stats" not in case else ""),
            record["peak_memory_gb"], record["busy_processors_before"],
            f"{entry['points_vs_analytic']['max_abs']:.6e}",
            f"{entry['points_vs_analytic']['mean_abs']:.6e}",
            f"{entry['point_555_vs_analytic']:+.6e}",
            f"{entry['boxes_main_vs_integrator']['max_abs']:.6e}",
            f"{entry['boxes_main_vs_integrator']['mean_abs']:.6e}",
            f"{max(v['max_abs'] for v in lines.values()):.6e}",
            f"{np.mean([v['mean_abs'] for v in lines.values()]):.6e}",
            f"{entry['source_box_vs_integrator']:+.6e}",
            f"{entry['balance']['relative_balance']:+.6e}",
            f"{attributes['removal']:.10e}", f"{attributes['out-flow']:.10e}",
            int(negative.sum()), f"{phi[negative].min():.3e}" if negative.any() else "",
            "identical" if np.array_equal(phi, production) else "differs",
            f"{relative.max():.3e}",
            f"{np.linalg.norm(phi - production) / np.linalg.norm(production):.3e}",
            f"{relative[shell].max():.3e}", f"{relative[~shell].max():.3e}",
            int((relative.max(axis=1) > 0).sum()), record["finished"]])
        for i, p in enumerate(c.POINTS):
            points.append([case, i + 1, *p, int(c.OUTSIDE[i]), f"{c.ANALYTIC[i]:.5e}",
                           f"{data['points'][i]:.8e}",
                           f"{data['points'][i] / c.ANALYTIC[i] - 1:+.6e}"])
        print("reduced", case, flush=True)
    write("cases.csv",
          ["case", "alpha", "directions_full_sphere", "directions_cone", "extra_rejection", "role",
           "processes", "threads", "environment", "solver_seconds", "volumetric_phase_seconds",
           "speedup_against_the_baseline_of_the_same_layout", "peak_memory_gb",
           "busy_processors_before",
           "max_abs_rel_error_20_points", "mean_abs_rel_error_20_points", "rel_error_source_center",
           "boxes_max_abs_rel_error", "boxes_mean_abs_rel_error", "lines_max_abs_rel_error",
           "lines_mean_abs_rel_error", "source_box_rel_error", "relative_balance", "removal_rate",
           "outflow_rate", "negative_nodal_values", "most_negative_value",
           "flux_against_production",
           "max_nodal_rel_difference_to_production", "rel_l2_difference_to_production",
           "max_rel_difference_cells_in_shell_R_to_1.25R", "max_rel_difference_other_cells",
           "cells_that_differ", "finished"], rows)
    write("accuracy_lines.csv", ["case", "line", "max_abs_rel_error", "mean_abs_rel_error",
                                 "min_rel_error", "max_rel_error"], line_rows)
    write("accuracy_points.csv", ["case", "point", "x_cm", "y_cm", "z_cm", "outside_source",
                                  "analytic_flux", "flux", "rel_error"], points)


def ranks():
    rows, balance = [], []
    for record in cases():
        seconds, _ = stats.read(os.path.join(RUNS, record["case"], "T3", "k3r_T3_TV.log"))
        local = np.array([seconds[r][1] for r in sorted(seconds)])
        for r in sorted(seconds):
            rows.append([record["case"], r, seconds[r][0], f"{seconds[r][1]:.3f}"])
        balance.append([record["case"], len(local), f"{record['solver_seconds']:.3f}",
                        f"{local.min():.3f}", f"{local.mean():.3f}", f"{local.max():.3f}",
                        int(local.argmax()), f"{local.max() / local.mean():.4f}",
                        f"{local.sum():.1f}", f"{local.sum() / len(local) / local.max():.4f}",
                        f"{np.sort(local)[-2]:.3f}" if len(local) > 1 else "",
                        f"{np.median(local):.3f}"])
    write("per_rank_seconds.csv", ["case", "rank", "cells", "local_seconds_in_the_projection"],
          rows)
    write("load_balance.csv",
          ["case", "processes", "solver_seconds", "local_seconds_min", "local_seconds_mean",
           "local_seconds_max", "slowest_rank", "max_over_mean", "sum_of_local_seconds",
           "mean_over_max_parallel_efficiency_of_the_phase", "second_slowest_seconds",
           "median_seconds"], balance)


def counts():
    rows, per_rank = [], []
    for record in cases():
        seconds, counted = stats.read(os.path.join(RUNS, record["case"], "T3", "k3r_T3_TV.log"))
        if not counted:
            continue
        for region, c in zip(stats.REGIONS, stats.totals(counted)):
            traced = max(1, c["traced"])
            met_sphere = c["generated"] - c["missed_sphere"]
            rows.append([record["case"], region] + [c[key] for key in stats.KEYS]
                        + [met_sphere, c["traced"] - c["nonzero"],
                           f"{c['generated'] / max(1, c['points']):.1f}",
                           f"{c['traced'] / max(1, c['points']):.1f}",
                           f"{met_sphere / max(1, c['generated']):.4f}",
                           f"{c['hit_box'] / max(1, met_sphere):.4f}",
                           f"{c['nonzero'] / traced:.4f}", f"{c['triangle_tests'] / traced:.1f}",
                           f"{c['nanoseconds'] / 1.0e9:.2f}",
                           f"{c['nanoseconds'] / 1.0e3 / traced:.3f}"])
        for (rank, region), values in sorted(counted.items()):
            per_rank.append([record["case"], rank, stats.REGIONS[region]]
                            + [values[key] for key in stats.KEYS])
    write("region_counts.csv",
          ["case", "region"] + stats.KEYS
          + ["met_sphere", "traced_with_zero_contribution", "generated_per_point",
             "traced_per_point",
             "fraction_of_generated_meeting_the_sphere", "fraction_of_those_meeting_the_source_box",
             "fraction_of_traced_with_nonzero_flux", "triangle_tests_per_traced_ray",
             "seconds_summed_over_processes", "microseconds_per_traced_ray"], rows)
    write("region_counts_per_rank.csv", ["case", "rank", "region"] + stats.KEYS, per_rank)


def derived():
    """A point of a region uses the full sphere when the region lies within alpha R (counts of
    A_stats) and the cone otherwise (counts of D_stats). The face points are beyond 1.25 R."""
    _, a = stats.read(os.path.join(RUNS, "A_stats", "T3", "k3r_T3_TV.log"))
    _, d = stats.read(os.path.join(RUNS, "D_stats", "T3", "k3r_T3_TV.log"))
    a, d = stats.totals(a), stats.totals(d)
    for region in (0, 4, 5):
        for key in stats.KEYS:
            assert key == "nanoseconds" or a[region][key] == d[region][key], (region, key)
    upper = [1.0, 1.05, 1.10, 1.25]
    rows = []
    for alpha in ("1.00", "1.05", "1.10", "1.25"):
        chosen = ([a[r] if upper[r] <= float(alpha) + 1e-12 else d[r] for r in range(4)]
                  + [a[4], a[5]])
        volume, shell = chosen[:5], chosen[1:4]

        def total(regions, key):
            return sum(c[key] for c in regions)

        rows.append([
            alpha, total(volume, "points"), total(shell, "points"),
            total(volume, "generated"), total(volume, "missed_sphere"), total(volume, "traced"),
            total(volume, "hit_box"), total(volume, "nonzero"),
            total(shell, "generated"), total(shell, "missed_sphere"), total(shell, "traced"),
            total(shell, "hit_box"), total(shell, "nonzero"),
            chosen[5]["traced"], chosen[5]["hit_box"],
            f"{total(volume, 'nanoseconds') / 1e9:.1f}", f"{total(shell, 'nanoseconds') / 1e9:.1f}",
            f"{chosen[5]['nanoseconds'] / 1e9:.1f}",
            f"{total(shell, 'traced') / total(volume, 'traced'):.5f}",
            f"{total(shell, 'nanoseconds') / total(chosen, 'nanoseconds'):.5f}"])
    write("rays_by_switching_factor.csv",
          ["alpha", "volume_points", "points_shell", "directions_generated_all_points",
           "directions_missing_the_sphere_all_points", "rays_traced_all_points",
           "rays_meeting_the_source_box_all_points", "rays_with_nonzero_flux_all_points",
           "directions_generated_shell", "directions_missing_the_sphere_shell", "rays_traced_shell",
           "rays_meeting_the_source_box_shell", "rays_with_nonzero_flux_shell",
           "rays_traced_face_points", "rays_meeting_the_source_box_face_points",
           "tracing_seconds_summed_all_points", "tracing_seconds_summed_shell",
           "tracing_seconds_summed_face_points", "shell_share_of_traced_rays",
           "shell_share_of_tracing_time"], rows)


def workload():
    seconds_a, a = stats.read(os.path.join(RUNS, "A_stats", "T3", "k3r_T3_TV.log"))
    _, d = stats.read(os.path.join(RUNS, "D_stats", "T3", "k3r_T3_TV.log"))
    timed, _ = stats.read(os.path.join(RUNS, "A_alpha1.25", "T3", "k3r_T3_TV.log"))
    boxed, _ = stats.read(os.path.join(RUNS, "E_alpha1.25_box", "T3", "k3r_T3_TV.log"))
    ranks_ = sorted(seconds_a)
    rows = []
    for r in ranks_:
        c = [a[r, region] for region in range(6)]
        near = sum(x["points"] for x in c[:4])
        traced = sum(x["traced"] for x in c)
        time = sum(x["nanoseconds"] for x in c) / 1e9
        rows.append([
            r, timed[r][0], f"{timed[r][1]:.3f}", f"{boxed[r][1]:.3f}", f"{seconds_a[r][1]:.3f}",
            c[0]["points"], sum(x["points"] for x in c[1:4]), c[4]["points"], c[5]["points"],
            sum(x["generated"] for x in c), traced, sum(x["hit_box"] for x in c),
            traced - sum(x["nonzero"] for x in c),
            f"{c[0]['nanoseconds'] / 1e9:.2f}",
            f"{sum(x['nanoseconds'] for x in c[1:4]) / 1e9:.2f}",
            f"{c[4]['nanoseconds'] / 1e9:.2f}", f"{c[5]['nanoseconds'] / 1e9:.2f}", f"{time:.2f}",
            f"{seconds_a[r][1] - time:.2f}", f"{1e6 * time / traced:.3f}",
            f"{sum(x['triangle_tests'] for x in c) / traced:.2f}",
            f"{sum(x['segments'] for x in c) / traced:.3f}", near])
    write("per_rank_workload.csv",
          ["rank", "cells", "local_seconds_timing_run_A", "local_seconds_timing_run_E_box_test",
           "local_seconds_run_A_stats", "points_rho_le_R", "points_shell_R_to_1.25R",
           "points_beyond_1.25R", "boundary_face_points", "directions_generated", "rays_traced",
           "rays_meeting_the_source_box", "rays_traced_with_zero_contribution",
           "tracing_seconds_rho_le_R", "tracing_seconds_shell", "tracing_seconds_beyond_1.25R",
           "tracing_seconds_face_points", "tracing_seconds_all",
           "local_seconds_outside_the_tracing_of_rays", "microseconds_per_traced_ray",
           "triangle_tests_per_traced_ray", "hull_segments_per_traced_ray",
           "points_within_1.25R"], rows)
    upper = [1.0, 1.05, 1.10, 1.25]
    rows = []
    for alpha in ("1.00", "1.05", "1.10", "1.25"):
        for name, key in (("as implemented", "traced"), ("box test", "hit_box")):
            per = np.array([sum((a if region > 3 or upper[region] <= float(alpha) + 1e-12
                                 else d)[r, region][key]
                                for region in range(6)) for r in ranks_], dtype=float)
            generated = sum((a if region > 3 or upper[region] <= float(alpha) + 1e-12
                             else d)[r, region]["generated"]
                            for region in range(6) for r in ranks_)
            rows.append([alpha, name, generated, int(per.sum()), int(per.min()),
                         f"{per.mean():.0f}",
                         int(per.max()), int(per.argmax()), f"{per.max() / per.mean():.4f}"])
    write("rays_per_process.csv",
          ["alpha", "variant", "directions_generated_volume_and_face_points", "rays_traced_total",
           "rays_traced_min_over_processes", "rays_traced_mean", "rays_traced_max",
           "process_with_most_rays", "max_over_mean"], rows)


def _reference(points):
    import kobayashi_reference as k
    return np.array([k.flux(p) for p in points])


def shell():
    """Relative L2 error against the reference flux, over the cells whose centroid is within
    1.6 R, with the quadrature rule of io.tet_error_terms (reference evaluated at its points)."""
    import multiprocessing
    import campaign_io as io
    cache = os.path.join(OUT, "shell_reference.npz")
    ids, nodes, _, _ = read_flux(os.path.join(PRODUCTION, "T3", "k3r_T3_TV.h5"))
    ratio = np.linalg.norm(nodes.mean(axis=1), axis=1) / R
    pick = np.nonzero(ratio <= 1.6)[0]
    collected = []

    def exact(points):
        collected.append(points.copy())
        return np.ones(len(points))

    io.tet_error_terms(nodes[pick], np.ones((len(pick), 4)), exact)
    points = np.concatenate(collected)
    if os.path.exists(cache) and np.array_equal(np.load(cache)["points"], points):
        reference = np.load(cache)["reference"]
    else:
        print("reference flux at", len(points), "points", flush=True)
        with multiprocessing.Pool(32) as pool:
            reference = np.concatenate(pool.map(_reference, np.array_split(points, 640)))
        np.savez_compressed(cache, points=points, reference=reference, cell_ids=ids[pick])
    position = [0]

    def from_cache(p):
        value = reference[position[0]:position[0] + len(p)]
        position[0] += len(p)
        return value

    zones = [("rho <= R", ratio[pick] <= 1.0),
             ("R < rho <= 1.05 R", (ratio[pick] > 1.0) & (ratio[pick] <= 1.05)),
             ("1.05 R < rho <= 1.10 R", (ratio[pick] > 1.05) & (ratio[pick] <= 1.10)),
             ("1.10 R < rho <= 1.25 R", (ratio[pick] > 1.10) & (ratio[pick] <= 1.25)),
             ("1.25 R < rho <= 1.6 R", ratio[pick] > 1.25),
             ("R < rho <= 1.25 R", (ratio[pick] > 1.0) & (ratio[pick] <= 1.25)),
             ("all cells within 1.6 R", np.ones(len(pick), dtype=bool))]
    rows = []
    runs = [("production", os.path.join(PRODUCTION, "T3", "k3r_T3_TV.h5"))] + [
        (r["case"], os.path.join(RUNS, r["case"], "T3", "k3r_T3_TV.h5")) for r in cases()]
    for case, path in runs:
        _, _, phi, _ = read_flux(path)
        position[0] = 0
        error, norm, _ = io.tet_error_terms(nodes[pick], phi[pick], from_cache)
        cell_error = np.sqrt(error / norm)
        for name, zone in zones:
            rows.append([case, name, int(zone.sum()),
                         f"{math.sqrt(error[zone].sum() / norm[zone].sum()):.6e}",
                         f"{cell_error[zone].max():.4e}", f"{np.median(cell_error[zone]):.4e}"])
        print("shell", case, flush=True)
    write("shell_l2.csv", ["case", "zone_of_the_cell_centroid", "cells", "relative_l2_error",
                           "largest_cell_error", "median_cell_error"], rows)


if __name__ == "__main__":
    steps = {"accuracy": accuracy, "ranks": ranks, "counts": counts, "derived": derived,
             "workload": workload, "shell": shell}
    for step in sys.argv[1:]:
        steps[step]()
