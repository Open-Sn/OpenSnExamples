#!/usr/bin/env python3
"""Checks that timing one-rank cases several at a time does not change their times.

usage: lanes_calibration.py [--tolerance 0.02]

The one-rank, one-thread cases of the set `dogleg` were first timed one at a time on a quiet
machine (runs/dogleg). `campaign.py dogleg --lanes N --folder-suffix _lanesN` times the same
cases N at a time, each pinned to its own core, the cores taken from the two sockets in turn
(runs/dogleg_lanesN). For every case with three quiet repetitions in both, this script
compares the two results (the shortest quiet solver time of each) and writes
data/lanes_calibration.json. It prints the largest N whose times all agree with the times
taken alone within the tolerance, or 1 when none does.
"""

import argparse
import glob
import json
import os

HERE = os.path.dirname(os.path.abspath(__file__))
REPO = os.path.dirname(HERE)


def timed(path):
    records = json.load(open(path)) if os.path.exists(path) else []
    return {r["name"]: r for r in records
            if r.get("complete") and not r.get("first_pass_only")
            and r.get("quiet_repetitions", 0) >= 3 and r["ranks"] == r["threads"] == 1}


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--tolerance", type=float, default=0.02)
    args = parser.parse_args()
    alone = timed(os.path.join(REPO, "runs", "dogleg", "cases.json"))
    result = {"tolerance": args.tolerance, "lanes": {}}
    chosen = 1
    for folder in sorted(glob.glob(os.path.join(REPO, "runs", "dogleg_lanes*")),
                         key=lambda f: int(f.rsplit("lanes", 1)[1])):
        lanes = int(folder.rsplit("lanes", 1)[1])
        together = timed(os.path.join(folder, "cases.json"))
        cases = {}
        for name in sorted(set(alone) & set(together)):
            a, t = alone[name], together[name]
            quiet = sorted(r["solver_seconds"] for r in t["repetitions"] if r["quiet"])
            cases[name] = {
                "alone_seconds": a["solver_seconds"],
                "alone_quiet_repetitions": sorted(r["solver_seconds"] for r in a["repetitions"]
                                                  if r["quiet"]),
                "together_seconds": t["solver_seconds"], "together_quiet_repetitions": quiet,
                "relative_difference": t["solver_seconds"] / a["solver_seconds"] - 1.0,
                "same_flux": a["repetitions"][0]["flux_sha256"]
                == t["repetitions"][0]["flux_sha256"],
            }
        if not cases:
            continue
        worst = max(abs(c["relative_difference"]) for c in cases.values())
        accepted = worst <= args.tolerance and all(c["same_flux"] for c in cases.values())
        result["lanes"][lanes] = {
            "cases": cases, "largest_relative_difference": worst,
            "accepted": accepted,
            "executable": next(iter(together.values()))["opensn"]["executable"]}
        if accepted:
            chosen = max(chosen, lanes)
    result["chosen_lanes"] = chosen
    json.dump(result, open(os.path.join(REPO, "data", "lanes_calibration.json"), "w"), indent=1)
    print(chosen)


if __name__ == "__main__":
    main()
