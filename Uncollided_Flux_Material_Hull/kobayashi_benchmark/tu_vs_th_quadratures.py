#!/usr/bin/env python3
"""Kobayashi problem 3, case ii, mesh T3 (T2r in the paper): Trace-Hull without the
conservation correction (TU) against Trace-Hull with it (TH) for the uncollided flux of n^3
point sources, for each angular quadrature of the collided discrete-ordinates solve.

Reads the *_case_ii.json files that kobayashi3_real.py writes and the logs beside them, in
--runs (the T3 folder of run_kobayashi3_real.sh, which makes TH with the four quadratures and TU
with the four quadratures for n = 2 and 8). The data of OpenSn 49d968252 had the TU runs with
4x8, 8x16 and 24x96 in a folder of their own (record_49d968252/kobayashi/run_tu_T3_quadratures.sh):
name it with --tu-runs.
Writes to --out (data/section6_followup_49d968252 holds the files of the manuscript):
  kobayashi3_case_ii_runs.csv        one row per solve (TH and TU), with the statistics of
                                     compare_kobayashi3_real.py against the GMVP values of
                                     Table 4 of NEA/NSC/DOC(2000)4
  kobayashi3_case_ii_points.csv      the 21 points of Table 4: uncollided, collided and total
                                     flux of TH and TU, and their differences
  kobayashi3_case_ii_TU_vs_TH.csv    largest differences between TU and TH per solve
The total flux is the value of the file; the uncollided flux is the entry "uncollided" of the
same file; the collided flux is their difference.
"""

import argparse
import csv
import json
import os
import sys

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import compare_kobayashi3_real as c  # noqa: E402

parser = argparse.ArgumentParser()
parser.add_argument("--runs", default=os.path.join(c.RUNS, "T3"))
parser.add_argument("--tu-runs", default=None,
                    help="folder of the TU runs with 4x8, 8x16 and 24x96, when not --runs")
parser.add_argument("--out", required=True)
args = parser.parse_args()
OUT = args.out
os.makedirs(OUT, exist_ok=True)


def read(n, variant, quadrature):
    apart = bool(args.tu_runs) and variant == "TU" and quadrature != "16x32"
    stem = os.path.join(args.tu_runs if apart else args.runs,
                        f"k3r_T3_n{n}_{variant}_ii_{quadrature}")
    data = json.load(open(stem + "_case_ii.json"))
    return data, c.log_info(stem + ".log"), "series of TU alone" if apart else "main series"


def write(name, header, rows):
    with open(os.path.join(OUT, name), "w", newline="") as file:
        writer = csv.writer(file, lineterminator="\n")
        writer.writerow(header)
        writer.writerows(rows)
    print("wrote", name, len(rows), "rows")


runs, points, differences = [], [], []
for n in (2, 8):
    for quadrature in ("4x8", "8x16", "16x32", "24x96"):
        pair = {}
        for variant in ("TH", "TU"):
            d, log, source = read(n, variant, quadrature)
            total = np.array(d["points"])
            uncollided = np.array(d["uncollided"]["points"])
            rel = total / c.GMVP - 1.0
            table = log.get("balance_table") or {}
            runs.append([n, n**3, quadrature, variant,
                         "TH without correction" if variant == "TU" else "TH with correction",
                         source, f"{np.abs(rel[c.OUTSIDE]).max():.6e}",
                         f"{np.abs(rel[c.OUTSIDE]).mean():.6e}", f"{rel[~c.OUTSIDE][0]:+.6e}",
                         f"{np.abs(rel[c.OUTSIDE] / c.FSD[c.OUTSIDE]).max():.2f}",
                         log.get("gmres_iterations", ""), f"{d['meta']['execute_seconds']:.2f}",
                         log.get("peak_memory_gb", ""), d["meta"]["ranks"],
                         table.get("Balance (Production - Loss)", table.get("Balance", "")),
                         json.dumps(table)])
            pair[variant] = (total, uncollided, d)
        (th, thu, dth), (tu, tuu, dtu) = pair["TH"], pair["TU"]
        for i, p in enumerate(c.POINTS):
            points.append([n, quadrature, i + 1, *p, int(c.OUTSIDE[i]), f"{c.GMVP[i]:.5e}",
                           f"{100 * c.FSD[i]:.3f}",
                           f"{thu[i]:.8e}", f"{tuu[i]:.8e}", f"{th[i] - thu[i]:.8e}",
                           f"{tu[i] - tuu[i]:.8e}", f"{th[i]:.8e}", f"{tu[i]:.8e}",
                           f"{th[i] / c.GMVP[i] - 1:+.6e}", f"{tu[i] / c.GMVP[i] - 1:+.6e}",
                           f"{tuu[i] / thu[i] - 1:+.3e}",
                           f"{(tu[i] - tuu[i]) / (th[i] - thu[i]) - 1:+.3e}",
                           f"{tu[i] / th[i] - 1:+.3e}"])
        lines = np.concatenate([np.array(dtu[key]) / np.array(dth[key]) - 1.0
                                for key in ("line_3A", "line_3B", "line_3C")])
        lines_u = np.concatenate([np.array(dtu["uncollided"][key])
                                  / np.array(dth["uncollided"][key]) - 1.0
                                  for key in ("line_3A", "line_3B", "line_3C")])
        rel_th, rel_tu = th / c.GMVP - 1.0, tu / c.GMVP - 1.0
        differences.append([
            n, quadrature, f"{np.abs(tuu / thu - 1).max():.3e}",
            f"{np.abs((tu - tuu) / (th - thu) - 1).max():.3e}", f"{np.abs(tu / th - 1).max():.3e}",
            f"{np.abs(tu / th - 1)[c.OUTSIDE].max():.3e}", f"{np.abs(lines_u).max():.3e}",
            f"{np.abs(lines).max():.3e}",
            f"{np.abs(rel_tu[c.OUTSIDE]).max() - np.abs(rel_th[c.OUTSIDE]).max():+.3e}",
            f"{np.abs(rel_tu[c.OUTSIDE]).mean() - np.abs(rel_th[c.OUTSIDE]).mean():+.3e}",
            f"{rel_tu[~c.OUTSIDE][0] - rel_th[~c.OUTSIDE][0]:+.3e}"])

write("kobayashi3_case_ii_runs.csv",
      ["n", "point_sources", "quadrature", "variant", "uncollided_method", "solve",
       "max_abs_rel_error_20_points_outside_source", "mean_abs_rel_error_20_points",
       "rel_error_source_center_5_5_5", "max_abs_rel_error_over_FSD", "gmres_iterations",
       "solve_seconds", "peak_memory_gb", "processes", "balance_production_minus_loss",
       "balance_table"], runs)
write("kobayashi3_case_ii_points.csv",
      ["n", "quadrature", "point", "x_cm", "y_cm", "z_cm", "outside_source", "GMVP", "FSD_percent",
       "uncollided_TH", "uncollided_TU", "collided_TH", "collided_TU", "total_TH", "total_TU",
       "rel_error_total_TH", "rel_error_total_TU", "TU_over_TH_minus_1_uncollided",
       "TU_over_TH_minus_1_collided", "TU_over_TH_minus_1_total"], points)
write("kobayashi3_case_ii_TU_vs_TH.csv",
      ["n", "quadrature", "max_abs_TU_over_TH_minus_1_uncollided_points",
       "same_collided_points", "same_total_points", "same_total_points_outside_source",
       "same_uncollided_lines_3A_3B_3C", "same_total_lines_3A_3B_3C",
       "change_of_max_abs_rel_error_TU_minus_TH", "change_of_mean_abs_rel_error",
       "change_of_rel_error_at_source_center"], differences)
