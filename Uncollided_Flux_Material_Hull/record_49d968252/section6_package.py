#!/usr/bin/env python3
"""Follow-up of Section 6: writes the inventory of the cases and the per-process times of the
instrumented chamber run, then assembles the portable directory
handoff/section6_campaign_2026-12-20/ and its archive (.tar.gz).

The directory repeats the paths of this repository (data/, figures/, scripts/), so it can be
unpacked over a clone. The three documents CAMPAIGN_SUMMARY.md, PROVENANCE_FOLLOWUP.md and
UNRESOLVED.md are kept in data/section6_followup_49d968252/ and copied to its top.
Run section6_summary.py, section6_consolidate.py, section6_flux_check.py,
section6_tw_accuracy.py, section6_balance.py, section6_random_blocks.py, section6_recover.py
and kobayashi_real/tu_vs_th_quadratures.py first.
"""

import csv
import json
import os
import re
import shutil
import tarfile

HERE = os.path.dirname(os.path.abspath(__file__))
REPO = os.path.dirname(os.path.dirname(HERE))
DATA = os.path.join(REPO, "data", "section6_followup_49d968252")
NEW = os.path.join(REPO, "runs", "section6_49d968252")
NAME = "section6_campaign_2026-12-20"
OUT = os.path.join(REPO, "handoff", NAME)
EXE = "~/repo/opensn-hull-unfold/build-oneapi/python/opensn"
PAPER_MESH = {"T3": "T2r", "T3r": "T2rr", "h10": "10 cm", "h7": "7 cm", "h5": "5 cm",
              "h10p2": "10/2 cm", "h5p2": "5/2 cm", "P": "P (polyhedral)"}
ALGORITHM = {"A": ("SW", "n/a"), "W": ("TW", "on"), "C": ("TH", "on"), "U": ("TH", "off")}
PRIORITY = {}
for case in ("dogleg_T3r_U_np1_nt1", "chamber_h5p2_U_np1_nt1", "chamber_h5p2_U_np16_nt1",
             "dogleg_P_U_np1_nt1"):
    PRIORITY[case] = "TH_RUN_REQUEST.md, essential"
for case in (["dogleg_T1_U_np1_nt1", "dogleg_T2_U_np1_nt1"]
             + [f"chamber_{m}_{s}_np1_nt1" for m in ("h10", "h5", "h10p2") for s in "UC"]
             + [f"dogleg_T3_U_np{n}_nt1" for n in (2, 4, 8)]):
    PRIORITY[case] = "TH_RUN_REQUEST.md, next"
for case in ([f"dogleg_{m}_{s}_np32_nt1" for m in ("T1", "T2", "P") for s in "UC"]
             + [f"chamber_{m}_{s}_np32_nt1" for m in ("h10", "h5", "h10p2") for s in "UC"]):
    PRIORITY[case] = "TH_RUN_REQUEST.md, optional"
for case, level in (("dogleg_T3r_W_np1_nt1", "high"), ("chamber_h7_W_np1_nt1", "high"),
                    ("chamber_h5_W_np1_nt1", "medium"), ("chamber_h10p2_W_np1_nt1", "low"),
                    ("chamber_h5p2_W_np1_nt1", "low")):
    PRIORITY[case] = ("author's later request for TW runs (not in TH_RUN_REQUEST.md), "
                      f"{level} priority")

HEADER = ["case", "requested_by", "problem", "mesh", "paper_mesh", "algorithm",
          "conservation_correction", "processes", "threads", "opensn_commit", "local_modifications",
          "successful_repetitions", "valid_repetitions", "origin", "status", "result_files",
          "raw_output_on_the_campaign_machine", "departure_from_protocol"]
rows = []
timings = {r["case"]: r for r in csv.DictReader(open(os.path.join(DATA, "timings.csv")))}
for case, r in timings.items():
    match = re.match(r"(dogleg|chamber)_(.*)_([ACUW])_np(\d+)_nt1$", case)
    problem, mesh, strategy, ranks = match.groups()
    algorithm, correction = ALGORITHM[strategy]
    control = bool(r["campaign_same_case_seconds"])
    departures = []
    if strategy == "W":
        departures.append("ONE run, not the shortest of three")
    if r["excluded"]:
        departures.append("excluded: " + r["excluded"] + "; replaced by later repetitions")
    if r["template_case"].split(":")[1] != case and not control:
        departures.append(f"command of {r['template_case'].split(':')[1]} with strategy "
                          f"{strategy}" + ("" if f"_np{ranks}_" in r["template_case"]
                                           else f" and launch '{r['launch']}'"))
    rows.append([case, "control added on 2026-12-19 (same case as the campaign)" if control
                 else PRIORITY[case],
                 "dog-leg duct" if problem == "dogleg" else "target chamber", mesh,
                 PAPER_MESH.get(mesh, mesh), algorithm, correction, ranks, 1, r["opensn_commit"],
                 "none", r["repetitions"], r["valid_repetitions"], "newly computed", "completed",
                 "timings.csv; times_%s.csv; cases_followup_%s.json; flux_checks.csv%s" % (
                     problem, problem, "; tw_vs_th.csv" if strategy == "W" else ""),
                 f"runs/section6_49d968252/{r['set']}/{case}.rep*.log, {case}.h5",
                 "; ".join(departures) or "none"])
rows.append(["chamber_h5p2_W_np1_nt1", PRIORITY["chamber_h5p2_W_np1_nt1"], "target chamber", "h5p2",
             "5/2 cm", "TW", "on", 1, 1, "49d968252", "none", 0, 0, "newly computed",
             "stopped deliberately by the author on 2026-12-20 after about 2 h of an expected "
             "11 to 13 h; no result; not to be restarted", "none",
             ("runs/section6_49d968252/chamber_walk/chamber_h5p2_W_np1_nt1.h5.incomplete "
              "(cells, no flux)"),
             "not finished"])
for n in (2, 8):
    for quadrature in ("4x8", "8x16", "16x32", "24x96"):
        new = quadrature != "16x32"
        rows.append([f"k3r_T3_n{n}_TU_ii_{quadrature}", "TH_RUN_REQUEST.md, Kobayashi case ii",
                     f"Kobayashi problem 3, case ii, {n**3} point sources", "T3", "T2r",
                     f"TH uncollided flux + discrete ordinates {quadrature}", "off", 32, 1,
                     "49d968252", "none", 1, 1,
                     "newly computed (collided solve on the TU uncollided flux of the "
                     "production run)"
                     if new else "recovered from an existing calculation (production run)",
                     "completed", "kobayashi3_case_ii_runs.csv; kobayashi3_case_ii_points.csv; "
                     "kobayashi3_case_ii_TU_vs_TH.csv",
                     ("scripts/kobayashi_real/runs/real_tu_quadratures/T3/" if new else
                      "~/repo/hull-paper-update/kobayashi/runs/real/T3/")
                     + f"k3r_T3_n{n}_TU_ii_{quadrature}.log, _case_ii.json",
                     "single solve; before it the launcher waited for a load below 2 instead of "
                     "the 0.5-processor rule; its time is not a timing result" if new else "none"])
for case, mesh, paper, ranks in (("diag_dogleg_T3_C_np1", "T3", "T2r", 1),
                                 ("diag_chamber_h5p2_C_np16", "h5p2", "5/2 cm", 16)):
    rows.append([case, "TH_RUN_REQUEST.md, cell balance",
                 "dog-leg duct" if "dogleg" in case else "target chamber", mesh, paper,
                 "TH, cell terms read before the correction", "on (the terms are read before it)",
                 ranks, 1, "49d968252",
                 ("diagnostic build ~/repo/opensn-hull-diag: "
                  "cell_balance/opensn_hull_diag_49d968252.patch"),
                 1, 1, "newly computed (instrumented, untimed)", "completed",
                 "cell_balance/*.csv, cell_balance/" + case + ".log",
                 f"runs/section6_49d968252/diag/{case}.log, {case}_residual.bin, {case}.h5",
                 ("instrumented build; not a timing run; "
                  "corrected flux identical bit for bit to the campaign")])
for name, what, source in (
        ("dogleg_convergence_U.csv", "duct convergence of U, both nested sequences and K",
         "data/dogleg_49d968252/cases.json"),
        ("chamber_convergence_U.csv", "chamber convergence of C and U",
         "data/chamber_49d968252/cases.json"),
        ("dogleg_lineout_<mesh>.csv", "duct centerline samples with phi_U (9 meshes)",
         "<case>_lineout.csv of the U runs on 16 processes of the campaign"),
        ("chamber_lines_h10p2.csv", "signed phi_U on the port, shield and arc lines, 10/2 cm",
         "chamber/chamber_h10p2_U_np16_nt1.h5 of the campaign"),
        ("dogleg_error_map_T3.csv + figures/dogleg_error_T3_U_z{5,35}.png",
         "cell errors and maps of U on T2r", "scaling/dogleg_T3_U_np1_nt1.h5 of the campaign"),
        ("blocks_random.csv", "relative L2 error of C, U and W with random materials",
         "blocks/blocks_b0_*.h5 of the campaign")):
    rows.append([name, "TH_RUN_REQUEST.md, diagnostics and figures", what, "", "", "", "", "", "",
                 "49d968252", "none", "", "",
                 "postprocessing of existing flux files or reduced data", "completed", name, source,
                 "none"])
with open(os.path.join(DATA, "case_inventory.csv"), "w", newline="") as file:
    writer = csv.writer(file, lineterminator="\n")
    writer.writerow(HEADER)
    writer.writerows(rows)
print("case_inventory.csv", len(rows), "rows")

# Per-process times of the instrumented chamber run (lines "DIAG rank ..." of its log).
log = open(os.path.join(DATA, "cell_balance", "diag_chamber_h5p2_C_np16.log")).read()
ranks = re.findall(r"DIAG rank (\d+) cells (\d+) ray tracing ([0-9.]+) correction ([0-9.]+)", log)
with open(os.path.join(DATA, "per_process_times_chamber_h5p2_np16.csv"), "w", newline="") as file:
    writer = csv.writer(file, lineterminator="\n")
    writer.writerow(["rank", "cells", "ray_tracing_seconds_local", "correction_seconds_local"])
    writer.writerows(ranks)
print("per-process rows", len(ranks))

if os.path.exists(OUT):
    shutil.rmtree(OUT)
os.makedirs(OUT)
shutil.copytree(DATA, os.path.join(OUT, "data", "section6_followup_49d968252"))
for document in ("CAMPAIGN_SUMMARY.md", "PROVENANCE_FOLLOWUP.md", "UNRESOLVED.md",
                 "case_inventory.csv"):
    shutil.copy(os.path.join(DATA, document), OUT)
os.makedirs(os.path.join(OUT, "figures"))
for figure in ("dogleg_error_T3_U_z5.png", "dogleg_error_T3_U_z35.png", "dogleg_error_T3_A_z5.png",
               "dogleg_error_T3_C_z5.png"):
    shutil.copy(os.path.join(REPO, "figures", figure), os.path.join(OUT, "figures"))
for script in ("update_49d968252/section6_timing.py", "update_49d968252/section6_summary.py",
               "update_49d968252/section6_consolidate.py",
               "update_49d968252/section6_flux_check.py",
               "update_49d968252/section6_tw_accuracy.py", "update_49d968252/section6_balance.py",
               "update_49d968252/section6_random_blocks.py", "update_49d968252/section6_recover.py",
               "update_49d968252/section6_package.py", "kobayashi_real/run_tu_T3_quadratures.sh",
               "kobayashi_real/tu_vs_th_quadratures.py", "visit_figures.py"):
    target = os.path.join(OUT, "scripts", script)
    os.makedirs(os.path.dirname(target), exist_ok=True)
    shutil.copy(os.path.join(REPO, "scripts", script), target)
with tarfile.open(OUT + ".tar.gz", "w:gz") as archive:
    archive.add(OUT, arcname=NAME)
size = os.path.getsize(OUT + ".tar.gz")
print("wrote", os.path.relpath(OUT + ".tar.gz", REPO), f"{size / 1e6:.2f} MB")
