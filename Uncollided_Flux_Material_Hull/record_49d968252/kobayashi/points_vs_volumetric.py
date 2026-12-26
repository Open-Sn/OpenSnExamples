#!/usr/bin/env python3
"""Kobayashi problem 3, case i, mesh T2r (T3 in file names), 32 processes: the cube represented
by 512 point sources (8 per direction, Trace-Hull without the conservation correction, TU)
against the cube as a volumetric source, with the same executable (OpenSn 32b531923), 2026-12-21.

  a  512 point sources, TU, 49d968252: production run of the paper
     (~/repo/hull-paper-update/kobayashi/runs/real/T3/k3r_T3_n8_TU, read only);
  b  512 point sources, TU, 32b531923: runs/points_vs_volumetric/P512_TU_32b531923
     (run_points_at_commit.sh);
  c  volumetric source, 32b531923: runs/volumetric_threshold/S_final_32b531923, as reduced in
     data/volumetric_box_followup_2026-12-20/box_followup.csv (not run again).

Writes data/points_vs_volumetric_32b531923/comparison.csv and run_record.json. The errors are
those of the unchanged compare_kobayashi3_real.py.
"""
import csv
import json
import os
import re
import subprocess
import sys

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
REPO = os.path.dirname(os.path.dirname(HERE))
sys.path.insert(0, HERE)
from volumetric_study_reduce import read_flux, PRODUCTION  # noqa: E402

RUNS = os.path.join(REPO, "runs", "points_vs_volumetric")
CASE = "P512_TU_32b531923"
OUT = os.path.join(REPO, "data", "points_vs_volumetric_32b531923")
NAME = "k3r_T3_n8_TU"


def solver_seconds(log):
    return float(re.findall(r"SolverExecuteSeconds=([0-9.]+)",
                            open(log, errors="replace").read())[-1])


def settings(log):
    """The lines of a log that state the hull, its search and the sources."""
    wanted = ("Added ", "Material hull:")
    lines = []
    for line in open(log, errors="replace"):
        if line.startswith("[0]") and any(w in line for w in wanted):
            # Without the time the hull took to build, which differs from run to run.
            lines.append(re.sub(r", built in [0-9.]+ s", "", line.split(None, 2)[2].strip()))
    return lines


def main():
    os.makedirs(OUT, exist_ok=True)
    record = [json.loads(line) for line in open(os.path.join(RUNS, "runs.jsonl"))
              if json.loads(line)["case"] == CASE][-1]
    assert record["rc"] == 0
    shared = record["busy_processors_during"] > record["ranks"] + 0.5

    # b: errors and balance with the comparison script of the paper.
    folder = os.path.join(RUNS, CASE)
    compared = os.path.join(folder, "cmp")
    subprocess.run([sys.executable, "-I", os.path.join(HERE, "compare_kobayashi3_real.py"),
                    "--runs", folder, "--ps", os.path.join(PRODUCTION, "ps_reference.json"),
                    "--out", compared],
                   check=True, stdout=subprocess.DEVNULL)
    new = [e for e in json.load(open(os.path.join(compared, "summary.json")))["case_i"]
           if (e["mesh"], e["n"], e["variant"]) == ("T3", 8, "TU")][0]
    new_log = os.path.join(folder, "T3", NAME + ".log")
    assert abs(solver_seconds(new_log) - record["solver_seconds"]) < 1e-6

    # a: the tracked summary of the paper, and its raw log for the time and the settings.
    summary = json.load(open(os.path.join(REPO, "data", "kobayashi3_real_49d968252",
                                          "summary.json")))
    old = [e for e in summary["case_i"] if (e["mesh"], e["n"], e["variant"]) == ("T3", 8, "TU")][0]
    old_log = os.path.join(PRODUCTION, "T3", NAME + ".log")
    old_seconds = solver_seconds(old_log)
    assert abs(old_seconds - old["execute_seconds"]) < 1e-5

    # Flux of b against a, node by node.
    _, _, phi_old, _ = read_flux(os.path.join(PRODUCTION, "T3", NAME + ".h5"))
    _, _, phi_new, _ = read_flux(os.path.join(folder, "T3", NAME + ".h5"))
    relative = np.abs(phi_new - phi_old) / np.abs(phi_old)
    flux = {"identical": bool(np.array_equal(phi_new, phi_old)),
            "max_nodal_rel_difference": float(relative.max()),
            "rel_l2_difference": float(np.linalg.norm(phi_new - phi_old) / np.linalg.norm(phi_old))}

    # c: the tracked row of the volumetric source at 32b531923.
    box = os.path.join(REPO, "data", "volumetric_box_followup_2026-12-20", "box_followup.csv")
    vol = [r for r in csv.DictReader(open(box))
           if r["case_folder"] == "S_final_32b531923" and r["mesh"] == "T2r"][0]
    assert vol["time_is_a_timing"] == "yes"

    def row(label, code, source, seconds, machine, max_error, mean_error, center, balance,
            flux_note, finished):
        return [label, code, source, "T2r", 32, f"{seconds:.3f}", machine, f"{max_error:.6e}",
                f"{mean_error:.6e}", f"{center:+.6e}", f"{balance:+.6e}", flux_note, finished]

    rows = [
        row("a", "49d968252", "512 point sources, TH without correction", old_seconds,
            "idle (campaign of the paper), not measured during the run",
            old["points_vs_analytic"]["max_abs"], old["points_vs_analytic"]["mean_abs"],
            old["point_555_vs_analytic"], old["balance"]["relative_balance"], "reference of row b",
            "2026-12-07T01:56:44"),
        row("b", record["opensn_commit"], "512 point sources, TH without correction",
            record["solver_seconds"],
            f"{record['busy_processors_during']:.2f} processors in use during the run"
            + (" (shared: not a timing)" if shared else ""),
            new["points_vs_analytic"]["max_abs"], new["points_vs_analytic"]["mean_abs"],
            new["point_555_vs_analytic"], new["balance"]["relative_balance"],
            "identical to a" if flux["identical"] else
            f"against a: rel L2 {flux['rel_l2_difference']:.3e}, "
            f"max nodal {flux['max_nodal_rel_difference']:.3e}",
            record["finished"]),
        row("c", "32b531923", "volumetric source", float(vol["solver_seconds"]), vol["machine"],
            float(vol["max_error_20_points"]), float(vol["mean_error_20_points"]),
            float(vol["error_at_center_5_5_5"]), float(vol["relative_balance"]),
            "not comparable node by node with a point-source flux", vol["finished"]),
    ]
    header = ["row", "opensn_commit", "source", "mesh", "processes", "solver_seconds", "machine",
              "max_error_20_points", "mean_error_20_points", "error_at_center_5_5_5",
              "relative_balance", "flux", "finished"]
    with open(os.path.join(OUT, "comparison.csv"), "w", newline="") as file:
        csv.writer(file).writerows([header] + rows)

    b, c, a = record["solver_seconds"], float(vol["solver_seconds"]), old_seconds
    record.update({
        "time_is_a_timing": not shared,
        "flux_against_49d968252": flux,
        "settings_in_log_32b531923": settings(new_log),
        "settings_in_log_49d968252": settings(old_log),
        "num_sources": new["num_sources"],
        "peak_memory_gb_49d968252": old["peak_memory_gb"],
        "ratios": {"b_over_a": b / a, "c_over_b": c / b,
                   "reduction_of_c_relative_to_b_percent": 100 * (1 - c / b),
                   "reduction_of_c_relative_to_a_percent": 100 * (1 - c / a)},
    })
    with open(os.path.join(OUT, "run_record.json"), "w") as file:
        json.dump(record, file, indent=1)
    for r in rows:
        print(" | ".join(str(v) for v in r))
    print(json.dumps(record["ratios"], indent=1))
    print(json.dumps(flux, indent=1))
    print("settings equal:",
          record["settings_in_log_32b531923"] == record["settings_in_log_49d968252"])
    for line in record["settings_in_log_32b531923"]:
        print("  ", line)


if __name__ == "__main__":
    main()
