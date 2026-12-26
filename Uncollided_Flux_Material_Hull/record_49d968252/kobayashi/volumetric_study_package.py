#!/usr/bin/env python3
"""Study of the switch of the angular quadrature of the volumetric source: case inventory and
portable package.

Writes data/volumetric_threshold_49d968252/case_inventory.csv from
runs/volumetric_threshold/runs.jsonl, copies the logs of the runs to
data/volumetric_threshold_49d968252/logs/, and assembles
handoff/volumetric_threshold_2026-12-20/ and its archive (.tar.gz).
"""

import csv
import json
import os
import shutil
import tarfile

HERE = os.path.dirname(os.path.abspath(__file__))
REPO = os.path.dirname(os.path.dirname(HERE))
DATA = os.path.join(REPO, "data", "volumetric_threshold_49d968252")
RUNS = os.path.join(REPO, "runs", "volumetric_threshold")
NAME = "volumetric_threshold_2026-12-20"
OUT = os.path.join(REPO, "handoff", NAME)
PAPER_MESH = {"T1": "T1", "T2": "T2", "T3": "T2r"}
ROLE = {
    "smoke_default": "validation of the study build on the coarse mesh, no switch set",
    "smoke_box1_stats": "validation of the box test and of the counters on the coarse mesh",
    "smoke_box1": "box test on the coarse mesh, timing",
    "smoke_box2": "box test with the ray cut at the box, coarse mesh, timing",
    "A_alpha1.25": "case A of the brief; matched baseline; timing",
    "B_alpha1.10": "case B of the brief; timing",
    "C_alpha1.05": "case C of the brief; timing",
    "D_alpha1.00": "case D of the brief; timing",
    "E_alpha1.25_box": ("item 18: original quadrature, rays that miss the box of the source "
                        "left out; timing"),
    "F_alpha1.00_box": "box test together with the switch at R; timing",
    "A_stats": "counters and file of the quadrature points, switch at 1.25 R; not a timing run",
    "D_stats": "counters and file of the quadrature points, switch at R; not a timing run",
    "H_alpha1.25_box_np1_nt32": "item 19: box test, one process with 32 threads; timing",
    "G_alpha1.25_np1_nt32": "item 19: matched baseline, one process with 32 threads; timing",
    "I_alpha1.25_box2": "box test with the ray cut at the box; timing",
}


def alpha_of(environment):
    for item in environment.split():
        if item.startswith("OPENSN_VOL_ALPHA="):
            return item.split("=")[1]
    return "1.25"


def main():
    rows = []
    os.makedirs(os.path.join(DATA, "logs"), exist_ok=True)
    for line in open(os.path.join(RUNS, "runs.jsonl")):
        r = json.loads(line)
        case, mesh = r["case"], r["mesh"]
        name = f"k3r_{mesh}_TV"
        shutil.copy(os.path.join(RUNS, case, mesh, name + ".log"),
                    os.path.join(DATA, "logs", f"{case}_{mesh}.log"))
        environment = r["environment"]
        instrumented = "OPENSN_VOL_STATS" in environment
        rows.append([
            case, "Kobayashi problem 3, case i, volumetric source (variant TV)", mesh,
            PAPER_MESH[mesh], r["ranks"], r["threads"], alpha_of(environment), "32x64", "16x32",
            environment or "none (all switches off)", ROLE[case],
            ("49d968252 + study switches (opensn_hull_diag_49d968252_study.patch), "
             "oneAPI 2026.2.0 Release"),
            1, r["rc"], "completed" if r["rc"] == 0 else "failed",
            f"{r['solver_seconds']:.3f}", f"{r['wall_seconds']:.1f}", r["peak_memory_gb"],
            r["busy_processors_before"], "no" if instrumented else "yes", r["finished"],
            f"runs/volumetric_threshold/{case}/{mesh}/{name}.{{log,h5}}, {name}_case_i.json"
            + (", qp_*.<rank>" if "QP_FILE" in environment else ""),
            f"logs/{case}_{mesh}.log", r["command"]])
    rows.append([
        "k3r_T3_TV (production)", "Kobayashi problem 3, case i, volumetric source (variant TV)",
        "T3", "T2r", 32, 1, "1.25", "32x64", "16x32", "none",
        ("production run of the manuscript; reference of "
         "the comparisons; not run again"),
        "49d968252, oneAPI 2026.2.0 Release (production executable)",
        1, 0, "existing result, reused", "1435.900", "", "7.589", "", "yes", "2026-12-07",
        "~/repo/hull-paper-update/kobayashi/runs/real/T3/k3r_T3_TV.{log,h5}", "", ""])
    with open(os.path.join(DATA, "case_inventory.csv"), "w", newline="") as file:
        writer = csv.writer(file, lineterminator="\n")
        writer.writerow([
            "case", "problem", "mesh_in_the_data", "mesh_in_the_manuscript", "processes",
            "threads_per_process", "alpha", "directions_full_sphere", "directions_cone",
            "environment_switches", "role", "executable", "runs", "return_code", "status",
            "solver_seconds", "wall_seconds_of_the_command", "peak_memory_gb",
            "processors_busy_before_the_run", "valid_as_a_timing", "finished", "raw_output",
            "log_in_this_package", "command"])
        writer.writerows(rows)
    print("case_inventory.csv", len(rows), "rows")

    if os.path.exists(OUT):
        shutil.rmtree(OUT)
    os.makedirs(OUT)
    shutil.copytree(DATA, os.path.join(OUT, "data", "volumetric_threshold_49d968252"),
                    ignore=shutil.ignore_patterns("shell_reference.npz"))
    for document in ("VOLUMETRIC_THRESHOLD_STUDY.md", "IMPLEMENTATION.md", "case_inventory.csv"):
        shutil.copy(os.path.join(DATA, document), OUT)
    target = os.path.join(OUT, "data", "diagnostics_49d968252")
    os.makedirs(target)
    for name in ("volumetric_directions.csv", "volumetric_near_far.csv",
                 "volumetric_near_far_meta.json", "volumetric_threads.csv"):
        shutil.copy(os.path.join(REPO, "data", "diagnostics_49d968252", name), target)
    target = os.path.join(OUT, "scripts", "kobayashi_real")
    os.makedirs(target)
    for script in ("run_volumetric_threshold.sh", "volumetric_study_stats.py",
                   "volumetric_study_reduce.py", "volumetric_pointwise.py",
                   "volumetric_study_figures.py", "volumetric_study_package.py",
                   "kobayashi_reference.py", "kobayashi3_real.py", "compare_kobayashi3_real.py"):
        shutil.copy(os.path.join(HERE, script), target)
    shutil.copy(os.path.join(REPO, "scripts", "campaign_io.py"), os.path.join(OUT, "scripts"))
    target = os.path.join(OUT, "runs", "volumetric_threshold")
    os.makedirs(target)
    # the run I was started by hand
    for name in ("runs.jsonl", "chain.sh", "chain2.sh", "chain.log"):
        shutil.copy(os.path.join(RUNS, name), target)
    with tarfile.open(OUT + ".tar.gz", "w:gz") as archive:
        archive.add(OUT, arcname=NAME)
    print("wrote", os.path.relpath(OUT + ".tar.gz", REPO),
          f"{os.path.getsize(OUT + '.tar.gz') / 1e6:.2f} MB")


if __name__ == "__main__":
    main()
