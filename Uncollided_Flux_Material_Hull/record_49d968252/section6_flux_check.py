#!/usr/bin/env python3
"""Follow-up of Section 6 (2026-12-19): the flux file of each new run of
runs/section6_49d968252/ against a flux file of the campaign of 49d968252 with the same mesh
and the same strategy (any number of processes). Cells are matched by their global id.
Writes data/section6_followup_49d968252/flux_checks.csv.
"""

import csv
import glob
import os
import re

import h5py
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
REPO = os.path.dirname(os.path.dirname(HERE))
NEW = os.path.join(REPO, "runs", "section6_49d968252")
RAW = os.path.expanduser("~/repo/hull-upstream-gates/paper_runs/paper_update_49d968252_oneapi")


def read(path):
    with h5py.File(path, "r") as file:
        ids = file["cell ids"][:]
        counts = file["cell node counts"][:].astype(np.int64)
        phi = file["0,0"][:]
        attributes = {key: float(file.attrs[key]) for key in ("production", "removal", "out-flow")}
    order = np.argsort(ids, kind="stable")
    offsets = np.concatenate(([0], np.cumsum(counts)))
    index = np.concatenate([np.arange(offsets[i], offsets[i + 1]) for i in order]) \
        if not np.array_equal(order, np.arange(len(ids))) else np.arange(len(phi))
    return ids[order], counts[order], phi[index], attributes


rows = []
for path in sorted(glob.glob(os.path.join(NEW, "*", "*_nt1.h5"))):
    case = os.path.basename(path)[:-3]
    if case.endswith("_diagnostics"):
        continue
    match = re.match(r"(.*)_([ACUW])_np(\d+)_nt1$", case)
    stem, strategy, ranks = match.group(1), match.group(2), int(match.group(3))
    candidates = [p for p in glob.glob(os.path.join(RAW, "*", f"{stem}_{strategy}_np*_nt1.h5"))]
    same = [p for p in candidates if os.path.basename(p)[:-3] == case]
    # W has no run on other meshes: compare with corrected TH (C), as the request asks.
    if not candidates and strategy == "W":
        candidates = glob.glob(os.path.join(RAW, "*", f"{stem}_C_np*_nt1.h5"))
    if not candidates:
        rows.append([case, "", "no flux file of the campaign with this mesh and strategy"]
                    + [""] * 5)
        continue
    reference = (same
                 or sorted(candidates, key=lambda p: int(re.search(r"_np(\d+)_", p).group(1))))[0]
    ids, counts, phi, a = read(path)
    rids, rcounts, rphi, b = read(reference)
    if not (np.array_equal(ids, rids) and np.array_equal(counts, rcounts)):
        rows.append([case, os.path.relpath(reference, RAW), "cells differ"] + [""] * 5)
        continue
    difference = np.abs(phi - rphi)
    scale = np.maximum(np.abs(rphi), 1.0e-300)
    rows.append([case, os.path.relpath(reference, RAW),
                 "identical" if np.array_equal(phi, rphi) else "differs", len(ids),
                 f"{(difference / scale).max():.3e}",
                 f"{np.linalg.norm(phi - rphi) / np.linalg.norm(rphi):.3e}",
                 f"{a['removal'] / b['removal'] - 1.0:.3e}",
                 f"{a['out-flow'] / b['out-flow'] - 1.0:.3e}"])
    print(*rows[-1], flush=True)

out = os.path.join(REPO, "data", "section6_followup_49d968252", "flux_checks.csv")
with open(out, "w", newline="") as file:
    writer = csv.writer(file, lineterminator="\n")
    writer.writerow(["new_case", "campaign_flux_file", "nodal_flux", "cells",
                     "largest_relative_difference", "relative_l2_difference",
                     "removal_relative_difference", "outflow_relative_difference"])
    writer.writerows(rows)
print("wrote", os.path.relpath(out, REPO), len(rows), "rows")
