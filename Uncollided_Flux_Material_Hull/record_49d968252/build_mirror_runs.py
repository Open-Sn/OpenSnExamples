#!/usr/bin/env python3
"""Builds mirror/runs/<set>/ for the paper's reduction scripts (copies in mirror/scripts/) from the
timing campaign of the paper update (OpenSn 49d968252, oneAPI 2026.2.0).

For every complete case of the paper's campaign (~/repo/opensn-hull-paper/runs/<set>/cases.json)
that the new campaign has timed (~/repo/hull-upstream-gates/paper_runs/<tag>/timing.jsonl), the
record is copied with the repetitions, the best repetition, the command and the OpenSn build of
the new campaign, and the files of the case are linked: <name>.log -> the log of the best
repetition, the flux, diagnostics and line files -> those of the new run. Cases not timed yet are
left out (the reduction reads only the records present).

A repetition is "quiet": the new campaign ran on a machine used by nothing else, one case at a
time. The load average before each repetition is that of the campaign's own previous run.

Usage: python3 build_mirror_runs.py [--tag paper_update_49d968252_oneapi]
"""
import argparse
import json
import os
import time

HERE = os.path.dirname(os.path.abspath(__file__))
MIRROR = os.path.join(HERE, "mirror")
PAPER_RUNS = os.path.expanduser("~/repo/opensn-hull-paper/runs")
NEW_RUNS = os.path.expanduser("~/repo/hull-upstream-gates/paper_runs")
OPENSN = os.path.expanduser("~/repo/opensn-hull-unfold")
# not in the campaign of the update (the cube was run on 2026-12-07, untimed)
SKIP = {"dogleg_lanes4", "dogleg_lanes8"}


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--tag", default="paper_update_49d968252_oneapi")
    args = parser.parse_args()
    new_root = os.path.join(NEW_RUNS, args.tag)
    timed = {}
    for line in open(os.path.join(new_root, "timing.jsonl")):
        r = json.loads(line)
        # set:case or set:case:repetitions; a case timed again replaces the earlier record
        timed[":".join(r["case"].split(":")[:2])] = r
    commit = os.popen(f"git -C {OPENSN} rev-parse HEAD").read().strip()
    opensn = {"commit": commit, "branch": "HEAD", "clean": True,
              "executable": os.path.join(OPENSN, "build-oneapi", "python", "opensn"),
              "compiler": "Intel oneAPI 2026.2.0 (module opensn/oneapi/2026.2.0)"}
    exe = opensn["executable"]
    opensn["executable_modified"] = time.strftime("%Y-%m-%dT%H:%M:%S",
                                                  time.localtime(os.path.getmtime(exe)))
    summary = {}
    for set_name in sorted(os.listdir(PAPER_RUNS)):
        path = os.path.join(PAPER_RUNS, set_name, "cases.json")
        if set_name in SKIP or not os.path.exists(path):
            continue
        out = os.path.join(MIRROR, "runs", set_name)
        os.makedirs(out, exist_ok=True)
        for name in os.listdir(out):
            if os.path.islink(os.path.join(out, name)):
                os.remove(os.path.join(out, name))
        files = os.listdir(os.path.join(new_root, set_name)) \
            if os.path.isdir(os.path.join(new_root, set_name)) else []
        records, missing = [], []
        for old in json.load(open(path)):
            if not old.get("complete"):
                continue
            t = timed.get(f"{set_name}:{old['name']}")
            good = [] if t is None else [x for x in t["repetitions"]
                                         if x["returncode"] == 0 and x["solver"] is not None]
            if not good:
                missing.append(old["name"])
                continue
            reps = [{"start": None, "load_before": [x["load_before"]],
                     "load_after": [x["load_after"]], "quiet": True,
                     "other_processors_during": None, "wall_seconds": x["wall"],
                     "solver_seconds": x["solver"], "rep": x["rep"]} for x in good]
            best = min(range(len(reps)), key=lambda i: reps[i]["solver_seconds"])
            record = dict(old)
            record.update(repetitions=reps, best_repetition=best, quiet_repetitions=len(reps),
                          solver_seconds=reps[best]["solver_seconds"], command=t["command"],
                          opensn=opensn, host=os.uname().nodename,
                          old_solver_seconds=old.get("solver_seconds"))
            records.append(record)
            name = old["name"]
            os.symlink(os.path.join(new_root, set_name, f"{name}.rep{reps[best]['rep']}.log"),
                       os.path.join(out, f"{name}.log"))
            for f in files:
                if (f.startswith(name + "_") or f == name + ".h5") and ".rep" not in f:
                    os.symlink(os.path.join(new_root, set_name, f), os.path.join(out, f))
        json.dump(records, open(os.path.join(out, "cases.json"), "w"), indent=1)
        summary[set_name] = (len(records), missing)
    for set_name, (n, missing) in summary.items():
        print(f"{set_name}: {n} cases, {len(missing)} not timed yet"
              + (f" ({', '.join(missing)})" if missing else ""))


if __name__ == "__main__":
    main()
