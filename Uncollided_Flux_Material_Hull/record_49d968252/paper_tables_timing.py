#!/usr/bin/env python3
"""Timing tables of the paper update (OpenSn 49d968252, oneAPI 2026.2.0), with the paper's own
reduction and table scripts.

Steps (each can be skipped with --no-<step>):
  runs    build_mirror_runs.py: mirror/runs/<set>/ from the timing campaign
          (~/repo/hull-upstream-gates/paper_runs/<tag>/timing.jsonl and the files of the runs)
  reduce  mirror/scripts/reduce_campaign.py <sets> -> mirror/data/<set>_49d968252/
  tables  mirror/scripts/make_paper_tables.py -> mirror/tables/*.tex
  figures mirror/scripts/make_paper_figures.py, the figures drawn from times -> mirror/figures/
  notes   tables_paper/timing_notes.md: old (42fea7481) against new, case by case

mirror/scripts/ holds copies of ~/repo/opensn-hull-paper/scripts/ with these changes only (marked
"hull-paper-update mirror" in the code): campaign_cases.OPENSN is ~/repo/opensn-hull-unfold; the
flux comparison with earlier commits reports the largest difference instead of stopping; the
meta.json conditions and timing rule are those of this campaign; the tables follow the wording
rules of 2026-12-06 (TH without correction, no rows of the search by cell); the counts of the
searches come from mirror/data/search_counts_49d968252 (../counts/queue_counts_after_timing.sh)
and fall back to search_counts_42fea7481 while it does not exist; tab:k3-points is not written
(it comes from kobayashi/paper_tables_real.py).

The data folders mirror/data/*_49d968252 are what goes into the paper repository; the tables are
then written there by the paper's make_paper_tables.py --commit 49d968252.

Usage: python3 paper_tables_timing.py [--tag paper_update_49d968252_oneapi] [--sets ...]
Run with the host python (numpy, h5py):
/opt/local/toolchains/2026.11/python/common-3.13.17/bin/python3
"""
import argparse
import csv
import json
import os
import subprocess
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
MIRROR = os.path.join(HERE, "mirror")
PAPER = os.path.expanduser("~/repo/opensn-hull-paper")
NEW, OLD = "49d968252", "42fea7481"
# Figures of the paper drawn from times, and search_cells from the count study (the others are
# drawn from fluxes, unchanged to round-off).
TIMING_FIGURES = ["blocks_cost", "dogleg_cost", "dogleg_phases", "scaling", "search_bins",
                  "search_scaling", "search_cells"]
# search last: it reads the others
SETS = ["cube", "kobayashi3", "blocks", "dogleg", "chamber", "search"]


def run(*args):
    print("+", " ".join(args), flush=True)
    subprocess.run([sys.executable, "-B", *args], cwd=os.path.join(MIRROR, "scripts"),
                   check=True)


def notes(sets):
    lines = ["# Timing tables of the paper update", "",
             "Written by `paper_tables_timing.py`. New: OpenSn 49d968252 "
             "(`~/repo/opensn-hull-unfold`, "
             "oneAPI 2026.2.0), the timing campaign of `~/repo/hull-upstream-gates/paper_runs/"
             "paper_update_49d968252_oneapi`, three repetitions, the shortest; one case at a time "
             "on a machine used by nothing else. Old: the paper's data (42fea7481).", "",
             "Flux: largest difference of the nodal fluxes relative to the largest flux, same "
             "case, old against new (`flux_against_earlier_commits.csv`). Hull triangles: the new "
             "build keeps the triangular faces whole (no split of each face into three).", ""]
    for name in sets:
        new_path = os.path.join(MIRROR, "data", f"{name}_{NEW}", "cases.json")
        if not os.path.exists(new_path):
            lines += [f"## {name}: not reduced", ""]
            continue
        new = json.load(open(new_path))
        old = {r["name"]: r for r in json.load(open(os.path.join(
            PAPER, "data", f"{name}_{OLD}", "cases.json")))}
        flux = {}
        path = os.path.join(MIRROR, "data", f"{name}_{NEW}", "flux_against_earlier_commits.csv")
        if os.path.exists(path):
            for row in csv.DictReader(open(path)):
                flux[row["case"]] = (row["largest_difference_relative_to_largest_flux"]
                                     if row["same_flux"] == "no" else "0 (same hash)")
        missing = sorted(n for n, r in old.items() if r.get("timing_rule_met")
                         and not any(c["name"] == n for c in new))
        lines += [f"## {name} ({len(new)} cases)", "",
                  "| Case | Solver old (s) | new (s) | new/old | spread of the 3 (%) | "
                  "hull triangles old -> new | flux difference |",
                  "|---|---|---|---|---|---|---|"]
        for r in sorted(new, key=lambda r: r["name"]):
            o = old.get(r["name"], {})
            times = r["solver_seconds_all"]
            spread = 100 * (max(times) / min(times) - 1) if len(times) > 1 else float("nan")
            ratio = (r["solver_seconds"] / o["solver_seconds"]
                     if o.get("solver_seconds") else float("nan"))
            lines.append(f"| {r['name']} | {o.get('solver_seconds', float('nan')):.3f} | "
                         f"{r['solver_seconds']:.3f} | {ratio:.2f} | {spread:.1f} | "
                         f"{o.get('hull_triangles')} -> {r.get('hull_triangles')} | "
                         f"{flux.get(r['name'], '')} |")
        if missing:
            lines += ["", f"Timed in the paper, not yet in the new data: {', '.join(missing)}"]
        lines.append("")
    out = os.path.join(HERE, "tables_paper", "timing_notes.md")
    open(out, "w").write("\n".join(lines))
    print("wrote", os.path.relpath(out, HERE))


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--tag", default="paper_update_49d968252_oneapi")
    parser.add_argument("--sets", nargs="+", default=SETS)
    for step in ("runs", "reduce", "tables", "figures", "notes"):
        parser.add_argument(f"--no-{step}", action="store_true")
    args = parser.parse_args()
    if not args.no_runs:
        subprocess.run([sys.executable, os.path.join(HERE, "build_mirror_runs.py"),
                        "--tag", args.tag], check=True)
    if not args.no_reduce:
        for name in args.sets:
            run("reduce_campaign.py", name)
    if not args.no_tables:
        run("make_paper_tables.py")
    if not args.no_figures:
        run("make_paper_figures.py", *TIMING_FIGURES, "--commit", NEW, "--search-commit", NEW)
    if not args.no_notes:
        os.makedirs(os.path.join(HERE, "tables_paper"), exist_ok=True)
        notes(args.sets)


if __name__ == "__main__":
    main()
