#!/usr/bin/env python3
"""Compares the reduced data of two OpenSn commits: solver times and fluxes, case by case.

usage: compare_commits.py OLD NEW [--min-seconds 1.0] [--band 0.10]

OLD and NEW are the first nine characters of two OpenSn commits that have folders
data/<set>_<commit>/. For every case that both have, the script reads the solver time of each
(cases.json) and the largest difference of the flux, relative to the largest flux
(flux_against_earlier_commits.csv of NEW, written by reduce_campaign.py when the raw runs of
OLD are at hand). It writes data/comparison_<NEW>_against_<OLD>.csv, one row per case, and
prints a summary in Markdown: the ratio of the times by method, and the timed cases longer than
--min-seconds whose ratio is outside 1 +- --band.

The methods are the keys of the campaign: A is the sweep with the cells near the source
traced by the walk from cell to cell (SW), B the sweep with these cells traced in the hull, W
the walk for every cell (TW), C the hull for every cell (TH), U as C without the conservation
correction. The cases of the searches of the hull are counted under their method.
"""

import argparse
import csv
import glob
import json
import os
import statistics

REPO = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
DATA = os.path.join(REPO, "data")
NAMES = {"A": "SW", "B": "sweep, hull near the source", "W": "TW", "C": "TH",
         "U": "TH without correction", None: "discrete ordinates"}


def cases_of(commit):
    found = {}
    for path in sorted(glob.glob(os.path.join(DATA, f"*_{commit}", "cases.json"))):
        folder = os.path.basename(os.path.dirname(path))
        for record in json.load(open(path)):
            if isinstance(record, dict) and "name" in record:
                found[record["name"]] = dict(record, folder=folder)
    return found


def flux_differences(commit, old):
    found = {}
    for path in glob.glob(os.path.join(DATA, f"*_{commit}", "flux_against_earlier_commits.csv")):
        for row in csv.DictReader(open(path)):
            if row["earlier_data"].endswith(old):
                found[row["case"]] = (row["same_flux"],
                                      row["largest_difference_relative_to_largest_flux"])
    return found


def main():
    parser = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    parser.add_argument("old")
    parser.add_argument("new")
    parser.add_argument("--min-seconds", type=float, default=1.0)
    parser.add_argument("--band", type=float, default=0.10)
    args = parser.parse_args()
    old, new = cases_of(args.old), cases_of(args.new)
    differences = flux_differences(args.new, args.old)

    rows = []
    for name in sorted(new):
        b, a = new[name], old.get(name)
        timed = bool(a and a.get("timing_rule_met") and b.get("timing_rule_met"))
        others = b.get("other_processors_during_all") or [None]
        same, difference = differences.get(name, ("", ""))
        rows.append({
            "case": name, "data": b["folder"], "method": b.get("strategy") or "",
            "ranks": b["ranks"], "threads": b["threads"],
            "seconds_old": f"{a['solver_seconds']:.4f}" if timed else "",
            "seconds_new": f"{b['solver_seconds']:.4f}" if b.get("timing_rule_met") else "",
            "ratio": f"{b['solver_seconds'] / a['solver_seconds']:.3f}" if timed else "",
            "other_processors_during_new": "" if others[0] is None else f"{min(others):.2f}",
            "same_flux_bit_for_bit": same, "largest_flux_difference": difference,
            "in_old": "yes" if a else "no"})
    out = os.path.join(DATA, f"comparison_{args.new}_against_{args.old}.csv")
    with open(out, "w", newline="") as file:
        writer = csv.DictWriter(file, fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)

    print(f"Cases at {args.new}: {len(rows)}; also at {args.old}: "
          f"{sum(r['in_old'] == 'yes' for r in rows)}; written to "
          f"{os.path.relpath(out, REPO)}\n")
    compared = [float(r["largest_flux_difference"]) for r in rows if r["largest_flux_difference"]
                and r["largest_flux_difference"] != "shapes differ"]
    same = sum(r["same_flux_bit_for_bit"] == "yes" for r in rows)
    if compared or same:
        print(f"Flux: {same} cases the same bit for bit; {len(compared)} cases differ, by at "
              f"most {max(compared, default=0.0):.1e} of the largest flux.\n")
    print(f"| Method | Timed cases | Sum at {args.old} (s) | Sum at {args.new} (s) | "
          "Ratio of the sums | Median ratio | Smallest | Largest |")
    print("|---|---:|---:|---:|---:|---:|---:|---:|")
    for method in ("C", "U", "A", "B", "W"):
        timed = [r for r in rows if r["ratio"] and r["method"] == method]
        if not timed:
            continue
        ratios = [float(r["ratio"]) for r in timed]
        a = sum(float(r["seconds_old"]) for r in timed)
        b = sum(float(r["seconds_new"]) for r in timed)
        print(f"| {NAMES[method]} (`{method}`) | {len(timed)} | {a:.0f} | {b:.0f} | {b / a:.2f} | "
              f"{statistics.median(ratios):.2f} | {min(ratios):.2f} | {max(ratios):.2f} |")
    outside = [r for r in rows if r["ratio"] and float(r["seconds_old"]) >= args.min_seconds
               and abs(float(r["ratio"]) - 1.0) > args.band]
    print(f"\nTimed cases of at least {args.min_seconds:g} s whose ratio is outside "
          f"1 +- {args.band:g}: {len(outside)}\n")
    if outside:
        print(f"| Case | Processes x threads | {args.old} (s) | {args.new} (s) | Ratio | "
              "Other processors during the run |")
        print("|---|---|---:|---:|---:|---:|")
        for r in sorted(outside, key=lambda r: -float(r["ratio"])):
            print(f"| `{r['case']}` | {r['ranks']} x {r['threads']} | "
                  f"{float(r['seconds_old']):.2f} | {float(r['seconds_new']):.2f} | "
                  f"{float(r['ratio']):.2f} | {r['other_processors_during_new']} |")


if __name__ == "__main__":
    main()
