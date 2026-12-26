#!/usr/bin/env python3
"""Follow-up of the study of the volumetric source (2026-12-20): the two changes kept for the
manuscript, on the three meshes of Kobayashi problem 3, case i, 32 processes, single runs.

  skip   directions whose ray misses the bounding box of the source and of its images are
         left out;
  stop   the other rays end where they leave the box (study build), or a hundredth of the
         radius of the bounding sphere past it (branch volumetric-source-box).

Codes: the production run of the paper (49d968252); the study build (49d968252 + switches read
from the environment, ~/repo/opensn-hull-diag); OpenSn main 877d8b46d; the branch
volumetric-source-box of ~/repo/opensn-vol-box: first main + the two changes (5b26f1bd7, runs
N_*), then b94b0784a (main + the exclusions of the tracer checked once) and 32b531923 (that
+ the two changes).

Reads runs/volumetric_threshold (runs.jsonl and the case folders) and the production runs
(~/repo/hull-paper-update/kobayashi/runs/real, read only); writes
data/volumetric_box_followup_2026-12-20/box_followup.csv. The errors are those of the unchanged
compare_kobayashi3_real.py. With the argument "check" it only writes check_cost_per_process.csv
and check_cost_summary.csv (see check_cost).
"""
import csv
import json
import os
import re
import shutil
import subprocess
import sys

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
REPO = os.path.dirname(os.path.dirname(HERE))
sys.path.insert(0, HERE)
from volumetric_study_reduce import read_flux, PRODUCTION, RUNS  # noqa: E402

OUT = os.path.join(REPO, "data", "volumetric_box_followup_2026-12-20")
PAPER_MESH = {"T1": "T1", "T2": "T2", "T3": "T2r"}
STUDY = "49d968252 + study switches"
FIX = "b94b0784a (main 877d8b46d + exclusions checked once)"
FINAL = "32b531923 (b94b0784a + the two changes), branch volumetric-source-box"
# case folder -> (code, change, role)
CASES = {
    "smoke_default": (STUDY, "none", "plain"),
    "smoke_box1": (STUDY, "skip", ""),
    "smoke_box2": (STUDY, "skip and stop at the box", ""),
    "A_alpha1.25": (STUDY, "none", "plain"),
    "E_alpha1.25_box": (STUDY, "skip", ""),
    "I_alpha1.25_box2": (STUDY, "skip and stop at the box", ""),
    "M_main_877d8b46d": ("main 877d8b46d", "none", "plain"),
    "N_branch_volumetric_source_box": ("branch volumetric-source-box",
                                       "skip and stop 0.01 R past the box", ""),
    # Exploratory runs of the branch on T1, the stop distance read from the environment.
    "X_experiment_pad_-1": ("branch volumetric-source-box, exploratory", "skip", ""),
    "X_experiment_pad_0": ("branch volumetric-source-box, exploratory",
                           "skip and stop at the box", ""),
    "X_experiment_pad_0.01": ("branch volumetric-source-box, exploratory",
                              "skip and stop 0.01 R past the box", ""),
    "X_experiment_pad_0.1": ("branch volumetric-source-box, exploratory",
                             "skip and stop 0.1 R past the box", ""),
    # Repetitions on an idle machine of the runs of 15:19 to 16:05, which shared the machine.
    "A_alpha1.25_rerun": (STUDY, "none", "plain"),
    "E_alpha1.25_box_rerun": (STUDY, "skip", ""),
    "I_alpha1.25_box2_rerun": (STUDY, "skip and stop at the box", ""),
    "M_main_877d8b46d_rerun": ("main 877d8b46d", "none", "plain"),
    "N_branch_rerun": ("branch volumetric-source-box", "skip and stop 0.01 R past the box", ""),
    # The cause of the slower volumetric source in main: the check of the sorted exclusions in
    # every call of BVHSegmentTracer::Trace. First main with that one call removed, then the
    # fix (each list checked once), then the fix with the two changes.
    "Q_main_nocheck": ("main 877d8b46d without the check in Trace (test)", "none", "plain"),
    "R_fix_b94b0784a": (FIX, "none", "plain"),
    "S_final_32b531923": (FINAL, "skip and stop 0.01 R past the box", ""),
}
# Another session of the same user used the machine from 15:05 on 2026-12-20 (a build of
# OpenSn, Python scripts, then a series of OpenSn runs). The launcher checked the machine only
# before each run until 16:20, so the runs that ended after 15:05 without a measurement during
# the run are not timings.
SHARED_FROM = "2026-12-20T15:05:00"
PLAIN_OF = {STUDY: STUDY, "main 877d8b46d": "main 877d8b46d",
            "branch volumetric-source-box": "main 877d8b46d",
            "branch volumetric-source-box, exploratory": "main 877d8b46d",
            "main 877d8b46d without the check in Trace (test)": "main 877d8b46d",
            FIX: FIX, FINAL: FIX}


def machine(record):
    """State of the machine during a run, and whether its time is a timing."""
    during = record.get("busy_processors_during")
    if during is not None:
        shared = during > record["ranks"] * record["threads"] + 0.5
        return f"{during:.2f} processors in use during the run", not shared
    if record["finished"] > SHARED_FROM:
        return "shared with another session, not measured", False
    return "idle before the run, not measured during it", True


def log_numbers(path):
    log = open(path, errors="replace").read()
    seconds = float(re.findall(r"SolverExecuteSeconds=([0-9.]+)", log)[-1])
    found = re.search(r"(\d+) rays traced again from a displaced start point, (\d+) rays left out",
                      log)
    return seconds, (int(found.group(1)), int(found.group(2))) if found else ("", "")


def errors(folder):
    compared = os.path.join(folder, "cmp")
    subprocess.run([sys.executable, "-I", os.path.join(HERE, "compare_kobayashi3_real.py"),
                    "--runs", folder, "--ps", os.path.join(PRODUCTION, "ps_reference.json"),
                    "--out", compared],
                   check=True, stdout=subprocess.DEVNULL)


def main():
    os.makedirs(OUT, exist_ok=True)
    records = {}
    for line in open(os.path.join(RUNS, "runs.jsonl")):
        r = json.loads(line)
        if r["case"] in CASES and r["rc"] == 0 and (r["ranks"], r["threads"]) == (32, 1):
            records[r["case"], r["mesh"]] = r
            os.makedirs(os.path.join(OUT, "logs"), exist_ok=True)
            name = f"k3r_{r['mesh']}_TV.log"
            shutil.copyfile(os.path.join(RUNS, r["case"], r["mesh"], name),
                            os.path.join(OUT, "logs", f"{r['case']}_{name}"))
    rows, plain = [], {}
    production = {}
    for mesh in PAPER_MESH:
        base = os.path.join(PRODUCTION, mesh, f"k3r_{mesh}_TV")
        seconds, rays = log_numbers(base + ".log")
        production[mesh] = read_flux(base + ".h5")[2]
        rows.append(["49d968252, production run of the paper", PAPER_MESH[mesh], "production",
                     "none", f"{seconds:.3f}", "idle (campaign of the paper)", "yes", "",
                     "reference", "", "", "", "", "", "", rays[0], rays[1], ""])
    for (case, mesh), r in records.items():
        # The plain run of a code on a mesh: the last one that is a timing.
        if CASES[case][2] == "plain" and machine(r)[1]:
            plain[CASES[case][0], mesh] = r["solver_seconds"]
    for (case, mesh), r in sorted(records.items(),
                                  key=lambda item: (item[0][1], list(CASES).index(item[0][0]))):
        code, change, _ = CASES[case]
        folder = os.path.join(RUNS, case)
        entry = [e for e in json.load(open(os.path.join(folder, "cmp", "summary.json")))["case_i"]
                 if e["mesh"] == mesh][0]
        _, _, phi, attributes = read_flux(os.path.join(folder, mesh, f"k3r_{mesh}_TV.h5"))
        reference = production[mesh]
        relative = np.abs(phi - reference) / np.abs(reference)
        _, rays = log_numbers(os.path.join(folder, mesh, f"k3r_{mesh}_TV.log"))
        state, timing = machine(r)
        base = plain.get((PLAIN_OF[code], mesh)) if timing else None
        rows.append([
            code, PAPER_MESH[mesh], case, change, f"{r['solver_seconds']:.3f}", state,
            "yes" if timing else "no", f"{r['solver_seconds'] / base:.4f}" if base else "",
            "identical" if np.array_equal(phi, reference) else "differs",
            f"{relative.max():.3e}",
            f"{np.linalg.norm(phi - reference) / np.linalg.norm(reference):.3e}",
            f"{entry['points_vs_analytic']['max_abs']:.6e}",
            f"{entry['points_vs_analytic']['mean_abs']:.6e}",
            f"{entry['point_555_vs_analytic']:+.6e}",
            f"{entry['balance']['relative_balance']:+.6e}",
            rays[0], rays[1], r["finished"]])
    header = ["code", "mesh", "case_folder", "change", "solver_seconds", "machine",
              "time_is_a_timing",
              "ratio_to_plain_run_of_same_code_and_mesh", "flux_against_production",
              "max_nodal_rel_difference_to_production", "rel_l2_difference_to_production",
              "max_error_20_points", "mean_error_20_points", "error_at_center_5_5_5",
              "relative_balance", "rays_retraced", "rays_left_out", "finished"]
    with open(os.path.join(OUT, "box_followup.csv"), "w", newline="") as file:
        csv.writer(file).writerows([header] + rows)
    for row in rows:
        print(" | ".join(str(v) for v in row[:11]))


# The check of the sorted exclusions timed alone (is_sorted_timing_*.cc of the output folder,
# icpx -O3 -DNDEBUG -std=c++20 -fPIC -fp-model=precise, one core, 2026-12-20): microseconds per
# call for the list of each mesh (the hull triangles on the reflecting planes).
CHECK_ALONE = {"T1": (814, 0.205), "T2": (1614, 0.399), "T3": (6456, 1.575)}


def check_cost():
    """The cost of the check in every trace, process by process: main lasts as long as its
    slowest process, and the check costs each process its number of rays times the cost of one
    check. Rays and seconds of each process: runs A_stats of the study build (49d968252, no
    check). Writes check_cost_per_process.csv and check_cost_summary.csv."""
    import volumetric_study_stats as stats
    records = {}
    for line in open(os.path.join(RUNS, "runs.jsonl")):
        r = json.loads(line)
        if r["rc"] == 0 and (r["ranks"], r["threads"]) == (32, 1):
            records[r["case"], r["mesh"]] = r["solver_seconds"]
    per_process, summary = [], []
    for mesh, (entries, alone) in CHECK_ALONE.items():
        seconds, counted = stats.read(os.path.join(RUNS, "A_stats", mesh, f"k3r_{mesh}_TV.log"))
        ranks = sorted(seconds)
        local = {r: seconds[r][1] for r in ranks}
        rays = {r: sum(counted[r, region]["traced"] for region in range(6)) for r in ranks}
        with_check = {r: local[r] + 1e-6 * alone * rays[r] for r in ranks}
        for r in ranks:
            per_process.append([PAPER_MESH[mesh], r, seconds[r][0], rays[r], f"{local[r]:.3f}",
                                f"{with_check[r]:.3f}"])
        main_seconds = records["M_main_877d8b46d_rerun", mesh]
        fix_seconds = records["R_fix_b94b0784a", mesh]
        most = max(ranks, key=rays.get)
        slowest = max(ranks, key=local.get)
        predicted = max(ranks, key=with_check.get)
        # Cost of one check for which the slowest process lasts as long as main did.
        low, high = 0.0, 1.0e-4
        for _ in range(100):
            middle = 0.5 * (low + high)
            if max(local[r] + middle * rays[r] for r in ranks) > main_seconds:
                high = middle
            else:
                low = middle
        total = sum(rays.values())
        summary.append([
            PAPER_MESH[mesh], entries, total, f"{total / len(ranks):.0f}", rays[most], most,
            f"{rays[most] * len(ranks) / total:.2f}", f"{local[most]:.1f}", slowest,
            f"{local[slowest]:.1f}", f"{alone:.3f}", predicted, f"{with_check[predicted]:.1f}",
            f"{main_seconds:.1f}", f"{fix_seconds:.1f}", f"{1e6 * high:.3f}",
            f"{1e6 * high / alone:.2f}"])
    with open(os.path.join(OUT, "check_cost_per_process.csv"), "w", newline="") as file:
        csv.writer(file).writerows(
            [["mesh", "process", "cells", "rays_traced", "seconds_without_the_check",
              "seconds_with_one_check_per_ray_timed_alone"]] + per_process)
    with open(os.path.join(OUT, "check_cost_summary.csv"), "w", newline="") as file:
        csv.writer(file).writerows(
            [["mesh", "excluded_triangles", "rays_all_processes", "rays_mean_per_process",
              "rays_of_the_process_with_most", "that_process", "most_over_mean",
              "its_seconds_without_the_check", "slowest_process_without_the_check", "its_seconds",
              "microseconds_per_check_timed_alone", "slowest_process_with_the_check_predicted",
              "its_seconds_predicted", "main_seconds_measured", "fix_seconds_measured",
              "microseconds_per_ray_that_give_the_time_of_main", "ratio_to_the_check_timed_alone"]]
            + summary)
    for row in summary:
        print(" | ".join(str(v) for v in row))


if __name__ == "__main__":
    if sys.argv[1:] == ["check"]:
        check_cost()
        sys.exit(0)
    for case in CASES:
        folder = os.path.join(RUNS, case)
        if os.path.isdir(folder):
            errors(folder)
    main()
