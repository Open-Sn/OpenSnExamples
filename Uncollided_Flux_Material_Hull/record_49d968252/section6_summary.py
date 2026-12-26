#!/usr/bin/env python3
"""Follow-up of Section 6 (2026-12-19): table of the new timings.

Reads runs/section6_49d968252/timing.jsonl (written by section6_timing.py; runs/ is not
tracked) and the logs of the repetitions, and writes to data/section6_followup_49d968252/:
  timing_records.jsonl  a copy of timing.jsonl
  timings.csv           one row per case: the solver time of every repetition, the shortest
                        among the valid ones, the phases and the peak memory of that
                        repetition, and the time of the campaign for the same case when the
                        campaign has it (the control cases)
A repetition is valid when it returned 0 and other processes used less than 0.5 processor
before and during it, the rule of scripts/campaign.py. TW cases have one run each.
"""

import csv
import json
import os
import re
import shutil

HERE = os.path.dirname(os.path.abspath(__file__))
REPO = os.path.dirname(os.path.dirname(HERE))
NEW = os.path.join(REPO, "runs", "section6_49d968252")
OUT = os.path.join(REPO, "data", "section6_followup_49d968252")
RAW = os.path.expanduser("~/repo/hull-upstream-gates/paper_runs/paper_update_49d968252_oneapi")
LIMIT = 0.5

campaign = {}
for line in open(os.path.join(RAW, "timing.jsonl")):
    record = json.loads(line)
    times = [r["solver"] for r in record["repetitions"] if r["returncode"] == 0 and r.get("solver")]
    if times:
        campaign[record["case"].split(":")[1]] = min(times)

cases = {}
for line in open(os.path.join(NEW, "timing.jsonl")):
    record = json.loads(line)
    entry = cases.setdefault(record["case"], dict(record, repetitions=[]))
    entry["repetitions"] += record["repetitions"]

rows = []
for name, record in cases.items():
    set_name, case = name.split(":")
    repetitions = sorted(record["repetitions"], key=lambda r: r["rep"])
    valid = [r for r in repetitions if r["returncode"] == 0
             and r["busy_processors_before"] < LIMIT and r["other_processors_during"] < LIMIT]
    best = min(valid, key=lambda r: r["solver"]) if valid else None
    peak = ""
    if best:
        log = open(os.path.join(NEW, set_name, f"{case}.rep{best['rep']}.log")).read()
        found = re.search(r"Total peak host memory usage: ([0-9.]+) GB", log)
        peak = found.group(1) if found else ""
    excluded = "; ".join(
        f"rep {r['rep']}: " + (f"returned {r['returncode']}" if r["returncode"] else
                               f"other processes used {r['other_processors_during']:.2f} processor")
        for r in repetitions if r not in valid)
    phases = best["phases"] if best else {}
    rows.append([case, set_name, record["template"], record["ranks"], len(repetitions),
                 " ".join(f"{r['solver']:.6f}" for r in repetitions),
                 f"{best['solver']:.6f}" if best else "", len(valid), excluded,
                 phases.get("Ray tracing", ""), phases.get("Conservation correction", ""),
                 phases.get("Bulk sweep", ""), peak,
                 f"{campaign[case]:.6f}" if case in campaign else "",
                 record["command"].split(" /home")[0], record["build"]["commit"]])

os.makedirs(OUT, exist_ok=True)
shutil.copyfile(os.path.join(NEW, "timing.jsonl"), os.path.join(OUT, "timing_records.jsonl"))
with open(os.path.join(OUT, "timings.csv"), "w", newline="") as file:
    writer = csv.writer(file, lineterminator="\n")
    writer.writerow(["case", "set", "template_case", "processes", "repetitions",
                     "solver_seconds_of_each", "shortest_valid_solver_seconds", "valid_repetitions",
                     "excluded", "ray_tracing_seconds", "correction_seconds", "bulk_sweep_seconds",
                     "peak_memory_gb", "campaign_same_case_seconds", "launch", "opensn_commit"])
    writer.writerows(rows)
for row in rows:
    print(f"{row[0]:28s} {row[6]:>11s}  valid {row[7]}/{row[4]}  "
          f"campaign {row[13] or '-':>10s}  {row[8]}")
