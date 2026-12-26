#!/usr/bin/env python3
"""Follow-up of Section 6: balance of the cells of Trace-Hull before the conservation
correction, from the files written by the diagnostic build (cell_balance/run_diag.sh).

For each cell K, with uncorrected quantities,
    R_K = Q_K + incoming leakage - outgoing leakage - collision rate
where Q_K is the part of the point source emitted into K, the incoming leakage is the
uncorrected outgoing leakage of the upwind cells through the incoming faces of K, and the
collision rate is sigma_t times the integral over K of the projected flux. R_K is in particles
per second, as the source strength S. "entering" is Q_K + incoming leakage.

Reads runs/section6_49d968252/diag/<case>_residual.bin (records: uint64 id, then source,
incoming, outgoing, collision, residual as doubles), <case>.h5 (cells) and
<case>_diagnostics.h5 (scale factors alpha of the correction of the same run).
Writes data/section6_followup_49d968252/cell_balance/:
  cell_balance_U.csv                one row per problem
  residual_distribution_<p>.csv     quantiles and counts by decade of |R|/S and |R|/entering
  residual_by_region_<p>.csv        by material region and by cut / not cut
  largest_cells_<p>.csv             the 25 cells of largest |R| and of largest |R|/entering
A chamber cell is cut by a beam edge by the rule of reduce_campaign.chamber_accuracy. A duct
cell is cut by a shadow boundary when the paths from the source to its four nodes (each moved
1e-6 of the way to the centroid) do not cross the same faces of the duct boxes.
"""

import csv
import os
import sys

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
REPO = os.path.dirname(os.path.dirname(HERE))
sys.path.insert(0, os.path.join(REPO, "scripts"))
import campaign_io as io  # noqa: E402
import kobayashi as kb  # noqa: E402
import target_chamber as tc  # noqa: E402

DIAG = os.path.join(REPO, "runs", "section6_49d968252", "diag")
OUT = os.path.join(REPO, "data", "section6_followup_49d968252", "cell_balance")
RECORD = np.dtype([("id", "<u8"), ("source", "<f8"), ("incoming", "<f8"), ("outgoing", "<f8"),
                   ("collision", "<f8"), ("R", "<f8")])


def write(name, header, rows):
    with open(os.path.join(OUT, name), "w", newline="") as file:
        writer = csv.writer(file, lineterminator="\n")
        writer.writerow(header)
        writer.writerows(rows)
    print("wrote", name, len(rows), "rows")


def duct_cut(nodes):
    """True for the cells whose four nodes do not see the duct boxes through the same faces."""
    inner = nodes + 1.0e-6 * (nodes.mean(axis=1, keepdims=True) - nodes)
    points = inner.reshape(-1, 3)
    signature = np.zeros(len(points), dtype=np.int64)
    for lower, upper in kb.DUCT:
        with np.errstate(divide="ignore", invalid="ignore"):
            t0 = np.array(lower)[None, :] / points
            t1 = np.array(upper)[None, :] / points
        near, far = np.minimum(t0, t1), np.maximum(t0, t1)
        near = np.where(np.isfinite(near), near, -np.inf)
        far = np.where(np.isfinite(far), far, np.inf)
        enter, leave = near.max(axis=1), far.min(axis=1)
        crosses = (enter < leave) & (enter < 1.0) & (leave > 0.0)
        enter_face = np.where(enter <= 0.0, 3, near.argmax(axis=1))      # 3: starts inside
        leave_face = np.where(leave >= 1.0, 3, far.argmin(axis=1))       # 3: ends inside
        code = np.where(crosses, 1 + enter_face * 4 + leave_face, 0)
        signature = signature * 17 + code
    signature = signature.reshape(-1, 4)
    return np.any(signature != signature[:, :1], axis=1)


def chamber_cut(nodes):
    flat = nodes.reshape(-1, 3)
    length = np.maximum(np.linalg.norm(flat, axis=1), 1.0e-300)
    leave = np.clip(tc.port_exit_radius(flat / length[:, None]).reshape(-1, 4),
                    tc.R_CHAMBER, tc.R_SHIELD)
    return (np.ptp(leave, axis=1) > 1.0e-9) & (np.linalg.norm(nodes, axis=2).max(axis=1)
                                               > tc.R_CHAMBER)


summary = []
for problem, case, paper_mesh in (("dogleg_T3", "diag_dogleg_T3_C_np1", "duct T2r"),
                                  ("chamber_h5p2", "diag_chamber_h5p2_C_np16", "chamber 5/2 cm")):
    data = np.fromfile(os.path.join(DIAG, case + "_residual.bin"), dtype=RECORD)
    data = data[np.argsort(data["id"])]
    ids, nodes, phi, sigma_t, attributes = io.read_flux(os.path.join(DIAG, case + ".h5"))
    assert np.array_equal(ids, data["id"])
    strength = attributes["source strength"]
    diagnostics = io.read_diagnostics(os.path.join(DIAG, case + "_diagnostics.h5"))
    alpha = np.ones(len(ids))
    alpha[np.searchsorted(ids, diagnostics["cell ids 0"])] = diagnostics["alpha 0"]
    centroid = nodes.mean(axis=1)
    radius = np.linalg.norm(centroid, axis=1)
    if problem.startswith("dogleg"):
        names = np.array(["source region", "duct", "shield"])[kb.regions(centroid)]
        cut = duct_cut(nodes)
        cut_name = "cut by a shadow boundary of the duct"
    else:
        block = {value: key for key, value in tc.SIGMA_T.items()}
        names = np.array(["", "chamber", "wall", "shield", "air"])[
            np.array([block[v] for v in sigma_t[:, 0]])]
        cut = chamber_cut(nodes)
        cut_name = "cut by a beam edge"
    R = data["R"]
    entering = data["source"] + data["incoming"]
    absolute = np.abs(R)
    ratio = np.where(entering > 0.0, absolute / np.where(entering > 0.0, entering, 1.0), 0.0)
    emitted = data["source"].sum()
    i, j = absolute.argmax(), ratio.argmax()
    deviation = np.abs(alpha - 1.0)
    summary.append([
        problem, paper_mesh, len(ids), f"{strength:.6e}", f"{emitted:.9e}",
        f"{absolute[i]:.9e}", f"{absolute[i] / strength:.4e}", int(ids[i]), names[i],
        f"{radius[i]:.2f}", int(cut[i]),
        f"{ratio[j]:.9e}", int(ids[j]), names[j], f"{radius[j]:.2f}", int(cut[j]),
        int((ratio > 0.01).sum()), int((ratio > 0.1).sum()),
        f"{R.sum():.9e}", f"{R.sum() / strength:.4e}", f"{absolute.sum():.9e}",
        f"{absolute.sum() / strength:.4e}", int(cut.sum()),
        int(((ratio > 0.01) & cut).sum()), f"{absolute[cut].sum() / absolute.sum():.4f}",
        int((deviation > 0.01).sum()), int(((deviation > 0.01) & (ratio > 0.01)).sum()),
        f"{deviation.max():.4e}"])

    rows = []
    for label, values in (("abs_R_over_source_strength", absolute / strength),
                          ("abs_R_over_entering", ratio)):
        for q in (0.5, 0.9, 0.99, 0.999, 0.9999, 1.0):
            rows.append([label, f"quantile {q}", f"{np.quantile(values, q):.6e}", ""])
        edges = 10.0 ** np.arange(-16, 1)
        counts = np.histogram(values, bins=np.concatenate(([0.0], edges, [np.inf])))[0]
        lows = ["0"] + [f"{e:.0e}" for e in edges]
        highs = [f"{e:.0e}" for e in edges] + ["inf"]
        for low, high, count in zip(lows, highs, counts):
            rows.append([label, f"cells with value in [{low}, {high})", int(count),
                         f"{count / len(values):.6f}"])
    write(f"residual_distribution_{problem}.csv",
          ["quantity", "statistic", "value", "fraction_of_cells"], rows)

    rows = []
    for name in sorted(set(names)):
        for flag in (0, 1):
            pick = (names == name) & (cut == bool(flag))
            if not pick.any():
                continue
            rows.append([name, flag, int(pick.sum()), f"{absolute[pick].max():.6e}",
                         f"{absolute[pick].max() / strength:.4e}", f"{absolute[pick].sum():.6e}",
                         f"{absolute[pick].sum() / absolute.sum():.4f}", f"{R[pick].sum():.6e}",
                         f"{ratio[pick].max():.4e}", f"{np.median(ratio[pick]):.4e}",
                         int((ratio[pick] > 0.01).sum()), int((ratio[pick] > 0.1).sum()),
                         int((deviation[pick] > 0.01).sum())])
    write(f"residual_by_region_{problem}.csv",
          ["region", cut_name.replace(" ", "_"), "cells", "largest_abs_R",
           "largest_abs_R_over_source_strength", "sum_abs_R", "share_of_sum_abs_R", "sum_R",
           "largest_abs_R_over_entering", "median_abs_R_over_entering",
           "cells_ratio_above_1_percent", "cells_ratio_above_10_percent",
           "cells_alpha_deviation_above_1_percent"], rows)

    rows = []
    for label, order in (("largest abs R", np.argsort(-absolute)[:25]),
                         ("largest abs R over entering", np.argsort(-ratio)[:25])):
        for rank, k in enumerate(order, start=1):
            rows.append([label, rank, int(ids[k]), f"{centroid[k, 0]:.3f}", f"{centroid[k, 1]:.3f}",
                         f"{centroid[k, 2]:.3f}", f"{radius[k]:.3f}", names[k], sigma_t[k, 0],
                         int(cut[k]), f"{R[k]:.6e}", f"{R[k] / strength:.4e}",
                         f"{entering[k]:.6e}", f"{ratio[k]:.4e}", f"{data['source'][k]:.6e}",
                         f"{data['incoming'][k]:.6e}", f"{data['outgoing'][k]:.6e}",
                         f"{data['collision'][k]:.6e}", f"{alpha[k] - 1.0:.4e}"])
    write(f"largest_cells_{problem}.csv",
          ["list", "rank", "cell_id", "x_cm", "y_cm", "z_cm", "distance_from_source_cm", "region",
           "sigma_t", cut_name.replace(" ", "_"), "R", "R_over_source_strength", "entering",
           "abs_R_over_entering", "Q", "incoming_leakage", "outgoing_leakage", "collision_rate",
           "alpha_minus_1_of_the_correction"], rows)

write("cell_balance_U.csv",
      ["problem", "mesh_in_paper", "cells", "source_strength", "source_emitted_into_cells",
       "largest_abs_R", "largest_abs_R_over_source_strength", "cell_of_largest_abs_R", "its_region",
       "its_distance_cm", "it_is_cut", "largest_abs_R_over_entering", "cell_of_largest_ratio",
       "its_region_2", "its_distance_cm_2", "it_is_cut_2", "cells_ratio_above_1_percent",
       "cells_ratio_above_10_percent", "sum_R", "sum_R_over_source_strength", "sum_abs_R",
       "sum_abs_R_over_source_strength", "cut_cells", "cut_cells_among_ratio_above_1_percent",
       "share_of_sum_abs_R_in_cut_cells", "cells_alpha_deviation_above_1_percent",
       "cells_with_both_above_1_percent", "largest_alpha_deviation"], summary)
