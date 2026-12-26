#!/usr/bin/env python3
"""Follow-up of Section 6: flux of each new Trace-Walk (W) run against Trace-Hull with the
conservation correction (C) on the same mesh. Both use the correction, so they should agree
to round-off. Cells are put in the order of their global id; the nodes of a cell keep the
order of the file, which is the same in both files (same mesh, same discretization).
Writes data/section6_followup_49d968252/tw_vs_th.csv.

Relative differences are |W - C| / |C| at the nodes where C is not zero. Because the nodal
values of a few cells at shadow edges nearly cancel, the same maximum is also given over the
nodes with |C| above 1e-6 of the largest |C| of their own cell, and for the cell averages.
"""

import csv
import glob
import os
import sys

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
REPO = os.path.dirname(os.path.dirname(HERE))
sys.path.insert(0, os.path.join(REPO, "scripts"))
import campaign_io as io  # noqa: E402

NEW = os.path.join(REPO, "runs", "section6_49d968252")
RAW = os.path.expanduser("~/repo/hull-upstream-gates/paper_runs/paper_update_49d968252_oneapi")

rows = []
for case, folder in (("dogleg_T3r_W_np1_nt1", "scaling_large"),
                     ("chamber_h7_W_np1_nt1", "chamber_walk"),
                     ("chamber_h5_W_np1_nt1", "chamber_walk"),
                     ("chamber_h10p2_W_np1_nt1", "chamber_walk")):
    stem = case.replace("_W_np1_nt1", "")
    reference = sorted(glob.glob(os.path.join(RAW, "*", f"{stem}_C_np*_nt1.h5")),
                       key=lambda p: int(p.split("_np")[1].split("_")[0]))[0]
    ids, nodes, w, _, aw = io.read_flux(os.path.join(NEW, folder, case + ".h5"))
    rids, rnodes, c, _, ac = io.read_flux(reference)
    assert np.array_equal(ids, rids) and np.array_equal(nodes, rnodes)
    w, c = w[:, :, 0], c[:, :, 0]
    difference = np.abs(w - c)
    nonzero = c != 0.0
    relative = np.where(nonzero, difference / np.where(nonzero, np.abs(c), 1.0), 0.0)
    significant = np.abs(c) > 1.0e-6 * np.abs(c).max(axis=1, keepdims=True)
    mean_w, mean_c = w.mean(axis=1), c.mean(axis=1)
    k = np.unravel_index(relative.argmax(), relative.shape)
    rows.append([case, os.path.relpath(reference, RAW), len(ids), w.size,
                 f"{difference.max():.4e}", f"{np.abs(c).max():.4e}",
                 f"{difference.max() / np.abs(c).max():.4e}",
                 f"{relative.max():.4e}", int((~nonzero).sum()),
                 f"{c[k]:.4e}", f"{np.abs(c[k[0]]).max():.4e}",
                 f"{relative[significant].max():.4e}",
                 int((relative > 1.0e-6).sum()), int((relative > 1.0e-9).sum()),
                 f"{(np.abs(mean_w - mean_c) / np.abs(mean_c)).max():.4e}",
                 f"{np.linalg.norm(w - c) / np.linalg.norm(c):.4e}",
                 int((w < 0).sum()), int((c < 0).sum()),
                 f"{aw['removal'] / ac['removal'] - 1.0:.3e}",
                 f"{aw['out-flow'] / ac['out-flow'] - 1.0:.3e}"])
    print(*rows[-1])

out = os.path.join(REPO, "data", "section6_followup_49d968252", "tw_vs_th.csv")
with open(out, "w", newline="") as file:
    writer = csv.writer(file, lineterminator="\n")
    writer.writerow(["tw_case", "corrected_th_flux_file_of_the_campaign", "cells", "nodal_values",
                     "largest_abs_difference", "largest_abs_reference_flux",
                     "largest_abs_difference_over_largest_reference",
                     "largest_nodal_relative_difference",
                     "nodes_with_zero_reference", "reference_value_at_that_node",
                     "largest_abs_reference_in_its_cell",
                     "largest_relative_difference_nodes_above_1e-6_of_cell_maximum",
                     "nodes_relative_above_1e-6", "nodes_relative_above_1e-9",
                     "largest_relative_difference_of_cell_averages", "relative_l2_difference",
                     "negative_nodes_TW", "negative_nodes_TH", "removal_relative_difference",
                     "outflow_relative_difference"])
    writer.writerows(rows)
