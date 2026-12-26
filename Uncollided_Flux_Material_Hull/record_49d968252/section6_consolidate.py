#!/usr/bin/env python3
"""Follow-up of Section 6: consolidated timing tables of the dog-leg duct and of the target
chamber, with every SW (A), TW (W), corrected TH (C) and uncorrected TH (U) measurement.

Reads
  data/{dogleg,chamber}_49d968252/cases.json  the reduced campaign (shortest of three)
  ~/repo/hull-upstream-gates/paper_runs/paper_update_49d968252_oneapi/timing.jsonl
                                              the repetitions of the campaign (read only)
  runs/section6_49d968252/timing.jsonl and the logs beside it   the follow-up
and writes to data/section6_followup_49d968252/:
  times_dogleg.csv, times_chamber.csv   the columns of data/<set>_49d968252/times.csv first,
        then: source, case, paper_mesh, method, protocol, valid_repetitions,
        solver_seconds_of_each, phase_sum, solver_minus_phase_sum, launch
  cases_followup_dogleg.json, cases_followup_chamber.json   the new cases with the keys of
        cases.json that a table script reads (name, set, mesh, strategy, ranks, threads,
        groups, timing_rule_met, solver_seconds, phase_times, ...). timing_rule_met is true
        only with three valid repetitions; single runs carry "single_run": true.
  timing_comparisons.csv   ratios between measured times; nothing is extrapolated
  th_scaling.csv           speed-up of U and of C against their own run on one process

solver_seconds is the wall time of solver.Execute() on rank 0, without mesh reading and
partitioning. The phase times are wall times of rank 0 in each phase. On one process they add
up to the solver time. On several processes they do not: rank 0 also waits for the slower
ranks between its phases, and that wait is in no phase (column solver_minus_phase_sum).
"""

import csv
import json
import os
import re
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
REPO = os.path.dirname(os.path.dirname(HERE))
sys.path.insert(0, os.path.join(REPO, "scripts"))
import campaign_io as io  # noqa: E402

NEW = os.path.join(REPO, "runs", "section6_49d968252")
OUT = os.path.join(REPO, "data", "section6_followup_49d968252")
RAW = os.path.expanduser("~/repo/hull-upstream-gates/paper_runs/paper_update_49d968252_oneapi")
LIMIT = 0.5
METHOD = {"A": "SW", "B": "SH (not in the paper)", "W": "TW", "C": "TH with correction",
          "U": "TH without correction"}
PAPER_MESH = {"T3": "T2r", "T3r": "T2rr", "h10": "10 cm", "h7": "7 cm", "h5": "5 cm",
              "h10p5": "10/5 cm", "h10p3": "10/3 cm", "h10p2": "10/2 cm", "h5p2": "5/2 cm"}
PHASE_COLUMNS = [p.lower().replace(" ", "_") for p in io.PHASES]

campaign_reps = {}
for line in open(os.path.join(RAW, "timing.jsonl")):
    record = json.loads(line)
    campaign_reps[record["case"].split(":", 1)[1]] = record

followup = {}
for line in open(os.path.join(NEW, "timing.jsonl")):
    record = json.loads(line)
    entry = followup.setdefault(record["case"], dict(record, repetitions=[]))
    entry["repetitions"] += record["repetitions"]


def row_of(problem, r, source, protocol, valid, each, launch):
    phases = r["phase_times"]
    total = sum(v for v in phases.values() if v)
    mesh = r["mesh"]
    return ([r["set"], mesh, r.get("num_cells", r.get("cells", "")), r.get("groups", 1),
             r["strategy"], r["ranks"], r["threads"], "yes" if r["timing_rule_met"] else "no",
             f"{r['solver_seconds']:.6f}"] + [phases.get(p) for p in io.PHASES]
            + [r.get("setup_seconds"), r["peak_memory_gb"], r["hull_triangles"]]
            + [source, r["name"], PAPER_MESH.get(mesh, mesh), METHOD[r["strategy"]], protocol,
               valid, each, f"{total:.3f}", f"{r['solver_seconds'] - total:.3f}", launch])


HEADER = (["set", "mesh", "cells", "groups", "strategy", "ranks", "threads", "timing_rule_met",
           "solver_seconds"] + PHASE_COLUMNS + ["setup_seconds", "peak_memory_gb", "hull_triangles"]
          + ["source", "case", "paper_mesh", "method", "protocol", "valid_repetitions",
             "solver_seconds_of_each", "phase_sum", "solver_minus_phase_sum", "launch"])

best = {}   # (problem, mesh, strategy, ranks) -> (solver_seconds, protocol, source), threads 1
for problem in ("dogleg", "chamber"):
    campaign = json.load(open(os.path.join(REPO, f"data/{problem}_49d968252/cases.json")))
    cells = {r["mesh"]: r.get("num_cells", r.get("cells")) for r in campaign
             if r.get("num_cells", r.get("cells"))}
    hull = {r["mesh"]: r["hull_triangles"] for r in campaign if r.get("hull_triangles")}
    rows, records = [], []
    for r in campaign:
        if r.get("groups", 1) != 1 or r["set"] == "multigroup":
            continue
        r.setdefault("num_cells" if problem == "dogleg" else "cells", cells.get(r["mesh"]))
        if r.get("num_cells", r.get("cells")) is None:
            r["num_cells" if problem == "dogleg" else "cells"] = cells.get(r["mesh"])
        reps = campaign_reps.get(r["name"], {}).get("repetitions", [])
        each = " ".join(f"{x['solver']:.6f}" for x in reps if x.get("solver"))
        launch = campaign_reps.get(r["name"], {}).get("command", "").split(" /home")[0]
        rows.append(row_of(problem, r, "campaign", "shortest of three", len(reps) or "", each,
                           launch))
        if r["threads"] == 1:
            best[problem, r["mesh"], r["strategy"], r["ranks"]] = (
                r["solver_seconds"], "shortest of three", "campaign")
    for name, record in followup.items():
        set_name, case = name.split(":")
        if not case.startswith(problem):
            continue
        match = re.match(rf"{problem}_(.*)_([ACUW])_np(\d+)_nt1$", case)
        mesh, strategy, ranks = match.group(1), match.group(2), int(match.group(3))
        repetitions = sorted(record["repetitions"], key=lambda x: x["rep"])
        valid = [x for x in repetitions if x["returncode"] == 0
                 and x["busy_processors_before"] < LIMIT and x["other_processors_during"] < LIMIT]
        shortest = min(valid, key=lambda x: x["solver"])
        log = io.read_log(os.path.join(NEW, set_name, f"{case}.rep{shortest['rep']}.log"))
        single = len(repetitions) == 1
        control = case in campaign_reps
        r = dict(log, name=case, set=set_name, mesh=mesh, strategy=strategy, ranks=ranks, threads=1,
                 groups=1, timing_rule_met=len(valid) >= 3, solver_seconds=shortest["solver"],
                 solver_seconds_all=[x["solver"] for x in repetitions],
                 solver_seconds_valid=[x["solver"] for x in valid],
                 other_processors_during_all=[x["other_processors_during"] for x in repetitions],
                 single_run=single, control_of_campaign_case=control,
                 opensn_commit=record["build"]["commit"], template_case=record["template"])
        r["num_cells" if problem == "dogleg" else "cells"] = cells[mesh]
        r["hull_triangles"] = r["hull_triangles"] or (None if strategy in "AW" else hull.get(mesh))
        protocol = "single run" if single else "shortest of three valid"
        source = "follow-up, control of a campaign case" if control else "follow-up"
        rows.append(row_of(problem, r, source, protocol, len(valid),
                           " ".join(f"{x['solver']:.6f}" for x in repetitions),
                           record["command"].split(" /home")[0]))
        records.append(r)
        if not control:
            best[problem, mesh, strategy, ranks] = (shortest["solver"], protocol, "follow-up")
    with open(os.path.join(OUT, f"times_{problem}.csv"), "w", newline="") as file:
        writer = csv.writer(file, lineterminator="\n")
        writer.writerow(HEADER)
        writer.writerows(rows)
    json.dump(records, open(os.path.join(OUT, f"cases_followup_{problem}.json"), "w"), indent=1)
    print(f"times_{problem}.csv: {len(rows)} rows, {len(records)} new records")

ORDER = {"dogleg": ["T1", "T1r", "T1rr", "T2", "T3", "T3r", "P", "K1", "K2"],
         "chamber": ["h10", "h7", "h5", "h10p5", "h10p3", "h10p2", "h5p2"]}


def note(*entries):
    kinds = sorted({e[1] for e in entries})
    return "; ".join(kinds) + " (" + ", ".join(sorted({e[2] for e in entries})) + ")"


rows, scaling = [], []
for problem, meshes in ORDER.items():
    for mesh in meshes:
        def get(s, n):
            return best.get((problem, mesh, s, n))

        for label, top, bottom, ranks in (
                ("TW over TH with correction, one process", "W", "C", 1),
                ("TW over TH without correction, one process", "W", "U", 1),
                ("SW over TH without correction, one process", "A", "U", 1),
                ("SW over TH with correction, one process", "A", "C", 1)):
            a, b = get(top, ranks), get(bottom, ranks)
            if a and b:
                rows.append([problem, mesh, PAPER_MESH.get(mesh, mesh), label, ranks,
                             f"{a[0]:.6f}", f"{b[0]:.6f}", f"{a[0] / b[0]:.3f}", note(a, b)])
        for ranks in (1, 2, 4, 8, 16, 32, 64):
            a, b = get("C", ranks), get("U", ranks)
            if a and b:
                rows.append([problem, mesh, PAPER_MESH.get(mesh, mesh),
                             "TH with correction over TH without, same processes", ranks,
                             f"{a[0]:.6f}", f"{b[0]:.6f}", f"{a[0] / b[0]:.3f}", note(a, b)])
        for strategy in "UC":
            one = get(strategy, 1)
            for ranks in (1, 2, 4, 8, 16, 32, 64):
                a = get(strategy, ranks)
                if a:
                    scaling.append([problem, mesh, PAPER_MESH.get(mesh, mesh), strategy,
                                    METHOD[strategy], ranks, f"{a[0]:.6f}",
                                    f"{one[0] / a[0]:.3f}" if one else "",
                                    f"{one[0] / a[0] / ranks:.3f}" if one else "",
                                    note(a, one) if one else note(a) + "; no run on one process"])
for name, header, data in (
        ("timing_comparisons.csv", ["problem", "mesh", "paper_mesh", "ratio", "processes",
                                    "numerator_seconds", "denominator_seconds", "value",
                                    "protocols_and_sources"], rows),
        ("th_scaling.csv", ["problem", "mesh", "paper_mesh", "strategy", "method", "processes",
                            "solver_seconds", "speedup_against_one_process", "efficiency",
                            "protocols_and_sources"], scaling)):
    with open(os.path.join(OUT, name), "w", newline="") as file:
        writer = csv.writer(file, lineterminator="\n")
        writer.writerow(header)
        writer.writerows(data)
    print(name, len(data), "rows")
