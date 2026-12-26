#!/usr/bin/env python3
"""Manuscript tables (LaTeX, booktabs) of the real Kobayashi problem 3 runs.

Reads data/kobayashi3_real_<commit>/summary.json (written by compare_kobayashi3_real.py --out
that folder) and, for the column of the discrete-ordinates solves without an uncollided flux,
data/kobayashi3_42fea7481 (the first campaign of the manuscript; those runs do not involve the
uncollided code). Writes the tables to tables/ (or --out) in the style of
scripts/make_paper_tables.py, and numbers.md in the data folder with the numbers quoted in the
text of the manuscript.

Wording rules of the manuscript: the run keys TU and TV never appear; TU is "TH without
correction" and TV is "TH" with "the volumetric source".

Statistics over points are over the 20 distinct points of Table 4 of the benchmark outside the
source cube ((5, 55, 5) is listed in two of its lines and counted once); (5, 5, 5) is given apart.

Usage: python3 paper_tables_real.py [--commit 49d968252] [--out ...] [--summary ...] [--notes ...]
"""
import argparse
import csv
import json
import os

HERE = os.path.dirname(os.path.abspath(__file__))
REPO = os.path.dirname(HERE)
OLD = os.path.join(REPO, "data", "kobayashi3_42fea7481")
HEADER = "% Written by kobayashi_benchmark/paper_tables_real.py from {}. Do not edit."
CELLS = {"T1": 4826, "T2": 13909, "T3": 111272}
# Name of the meshes in the paper: T3, the uniform refinement of T2, is T2r there. The data and
# the notes keep the names of the campaign.
PAPER_MESH = {"T3": "T2r"}
NS = (2, 3, 4, 6, 8)
QUADRATURES = ("4x8", "8x16", "16x32", "24x96")


# A run that the data of the commit does not have: its cells are written "--".
NOT_RUN = {"points_vs_analytic": {"max_abs": None, "mean_abs": None}, "execute_seconds": None}


def pct(x, digits=1):
    return "--" if x is None else f"{100 * x:.{digits}f}"


def signed(x, digits=1, tex=True):
    if x is None:
        return "--"
    text = f"{100 * x:+.{digits}f}"
    return text.replace("-", "$-$") if tex else text


def integer(n):
    return f"{n:,}".replace(",", "{,}")


def secs(x):
    if x is None:
        return "--"
    return f"{x:.0f}" if x >= 10 else f"{x:.1f}"


def table(source, align, header, rows):
    out = [HEADER.format(source), f"\\begin{{tabular}}{{{align}}}", "\\toprule", header + " \\\\",
           "\\midrule"]
    out += [" & ".join(row) + " \\\\" for row in rows]
    out += ["\\bottomrule", "\\end{tabular}", ""]
    return "\n".join(out)


def old_sn():
    """Discrete ordinates alone (no uncollided flux), T3, from the paper's campaign (42fea7481)."""
    cases = {r["name"]: r for r in json.load(open(os.path.join(OLD, "cases.json")))}
    rows = list(csv.DictReader(open(os.path.join(OLD, "points.csv"))))
    out = {}
    for q in QUADRATURES:
        unique = {}  # (5, 55, 5) is in two lines of the benchmark: count it once
        for r in rows:
            p = (float(r["x"]), float(r["y"]), float(r["z"]))
            if not all(c <= 10.0 for c in p):
                unique[p] = float(r[f"sn_{q}"]) / float(r["reference_case_ii"]) - 1.0
        errors = [abs(e) for e in unique.values()]
        out[q] = {"max_abs": max(errors), "mean_abs": sum(errors) / len(errors),
                  "points": len(errors),
                  "iterations": cases[f"kobayashi3_sn_{q}"].get("gmres_iterations")}
    return out


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--commit", default="49d968252",
                        help="OpenSn commit of data/kobayashi3_real_<commit>/summary.json")
    parser.add_argument("--summary")
    parser.add_argument("--out", default=os.path.join(REPO, "tables"))
    parser.add_argument("--notes")
    args = parser.parse_args()
    data = os.path.join(REPO, "data", f"kobayashi3_real_{args.commit}")
    args.summary = args.summary or os.path.join(data, "summary.json")
    args.notes = args.notes or os.path.join(data, "numbers.md")
    os.makedirs(args.out, exist_ok=True)
    s = json.load(open(args.summary))
    ci = {(e["mesh"], e["n"], e["variant"]): e for e in s["case_i"]}
    cii = {(e["mesh"], e["n"], e["variant"], e["quadrature"]): e for e in s["case_ii"]}
    psq = {e["n"]: e for e in s["point_source_quadrature"]}
    source = f"data/kobayashi3_real_{args.commit} (OpenSn {args.commit})"
    notes = []

    # Table 1: case i on T3, by representation of the source.
    rows = []
    for n in NS:
        th, tu = (ci[("T3", n, v)] for v in ("TH", "TU"))
        sw = ci.get(("T3", n, "SW"), NOT_RUN)
        # The paper gives SW only since 2026-12-13. SW on T3 with n = 6 and 8: the runs of
        # run_sw_T3_large.sh (2026-12-13/14), reduced with the production runs.
        sweep = sw
        q = psq[n]
        rows.append([f"{n}$^3$ = {integer(n ** 3)} points",
                     pct(q["points"]["max_abs"]), pct(q["points"]["mean_abs"]),
                     pct(sweep["points_vs_analytic"]["max_abs"]),
                     pct(sweep["points_vs_analytic"]["mean_abs"]),
                     pct(th["points_vs_analytic"]["max_abs"]),
                     pct(th["points_vs_analytic"]["mean_abs"]),
                     signed(th["point_555_vs_analytic"]),
                     secs(sw["execute_seconds"]),
                     secs(th["execute_seconds"]), secs(tu["execute_seconds"])])
    tv = ci[("T3", 0, "TV")]
    rows.append(["volumetric source", "--", "--", "--", "--",
                 pct(tv["points_vs_analytic"]["max_abs"]),
                 pct(tv["points_vs_analytic"]["mean_abs"]), signed(tv["point_555_vs_analytic"]),
                 "--", secs(tv["execute_seconds"]), "--"])
    open(os.path.join(args.out, "kobayashi3_case_i.tex"), "w").write(table(
        source, "lrrrrrrrrrr",
        "Source & \\multicolumn{2}{c}{Exact flux of the points} & "
        "\\multicolumn{2}{c}{SW} & \\multicolumn{2}{c}{TH} & $(5,5,5)$ & "
        "\\multicolumn{3}{c}{Solver (s)} \\\\\n"
        "\\cmidrule(lr){2-3}\\cmidrule(lr){4-5}\\cmidrule(lr){6-7}\\cmidrule(lr){9-11}\n"
        " & largest (\\%) & mean (\\%) & largest (\\%) & mean (\\%) & largest (\\%) & mean (\\%) & "
        "(\\%) & SW & TH & TH without correction", rows))

    # Table 2: case i on the three meshes.
    rows = []
    for mesh in ("T1", "T2", "T3"):
        sh = ci.get((mesh, 8, "SW"), NOT_RUN)  # sh: SW
        th, tv = ci[(mesh, 8, "TH")], ci[(mesh, 0, "TV")]
        rows.append([PAPER_MESH.get(mesh, mesh), integer(CELLS[mesh]),
                     pct(sh["points_vs_analytic"]["max_abs"]),
                     pct(sh["points_vs_analytic"]["mean_abs"]),
                     pct(th["points_vs_analytic"]["max_abs"]),
                     pct(th["points_vs_analytic"]["mean_abs"]),
                     pct(tv["points_vs_analytic"]["max_abs"]),
                     pct(tv["points_vs_analytic"]["mean_abs"]),
                     signed(th["point_555_vs_analytic"]), signed(tv["point_555_vs_analytic"]),
                     secs(th["execute_seconds"]), secs(tv["execute_seconds"])])
    open(os.path.join(args.out, "kobayashi3_meshes.tex"), "w").write(table(
        source, "lrrrrrrrrrrr",
        "Mesh & Cells & \\multicolumn{2}{c}{SW, 512 points} & "
        "\\multicolumn{2}{c}{TH, 512 points} & \\multicolumn{2}{c}{TH, volumetric source} & "
        "\\multicolumn{2}{c}{$(5,5,5)$ (\\%)} & \\multicolumn{2}{c}{TH, solver (s)} \\\\\n"
        "\\cmidrule(lr){3-4}\\cmidrule(lr){5-6}\\cmidrule(lr){7-8}\\cmidrule(lr){9-10}"
        "\\cmidrule(lr){11-12}\n"
        " & & largest (\\%) & mean (\\%) & largest (\\%) & mean (\\%) & "
        "largest (\\%) & mean (\\%) & "
        "512 points & volumetric & 512 points & volumetric", rows))

    # Table 3: case ii on T3 against the benchmark (replaces tables/kobayashi3_points.tex).
    # Discrete ordinates alone: the runs of this study (mode "sn") when all four are there, else
    # the paper's runs at 42fea7481.
    new_sn = {e["quadrature"]: e for e in s.get("sn", [])
              if e["mesh"] == "T3" and e["case"] == "ii"}
    if all(q in new_sn for q in QUADRATURES):
        sn = {q: {"max_abs": new_sn[q]["points_vs_reference"]["max_abs"],
                  "mean_abs": new_sn[q]["points_vs_reference"]["mean_abs"],
                  "iterations": new_sn[q]["gmres_iterations"]} for q in QUADRATURES}
        sn_source = "runs k3r_T3_DO_ii_* (discrete ordinates alone)"
        old = old_sn()
        notes_sn = [f"- discrete ordinates alone {q}, this study vs 42fea7481: largest "
                    f"{pct(sn[q]['max_abs'], 2)} vs {pct(old[q]['max_abs'], 2)}%, mean "
                    f"{pct(sn[q]['mean_abs'], 2)} vs {pct(old[q]['mean_abs'], 2)}%, iterations "
                    f"{sn[q]['iterations']} vs {old[q]['iterations']}" for q in QUADRATURES]
    else:
        sn = old_sn()
        sn_source = "data/kobayashi3_42fea7481 (discrete ordinates alone)"
        notes_sn = [f"- discrete ordinates alone {q} (42fea7481, recomputed over 20 points): "
                    f"largest {pct(sn[q]['max_abs'], 2)}%, mean {pct(sn[q]['mean_abs'], 2)}%"
                    for q in QUADRATURES]
    rows = []
    for quad in QUADRATURES:
        a, b, c = cii[("T3", 2, "TH", quad)], cii[("T3", 8, "TH", quad)], cii[("T3", 0, "TV", quad)]
        p, d = quad.split("x")
        rows.append([quad.replace("x", "$\\times$"), integer(int(p) * int(d)),
                     pct(sn[quad]["max_abs"]), pct(sn[quad]["mean_abs"]),
                     pct(a["points_vs_gmvp"]["max_abs"]), pct(a["points_vs_gmvp"]["mean_abs"]),
                     pct(b["points_vs_gmvp"]["max_abs"]), pct(b["points_vs_gmvp"]["mean_abs"]),
                     pct(c["points_vs_gmvp"]["max_abs"]), pct(c["points_vs_gmvp"]["mean_abs"]),
                     str(sn[quad]["iterations"]), str(c["gmres_iterations"])])
    open(os.path.join(args.out, "kobayashi3_points.tex"), "w").write(table(
        source + " and " + sn_source, "lrrrrrrrrrrr",
        "Quadrature & Directions & \\multicolumn{2}{c}{Discrete ordinates alone} & "
        "\\multicolumn{2}{c}{TH, 8 points} & \\multicolumn{2}{c}{TH, 512 points} & "
        "\\multicolumn{2}{c}{TH, volumetric source} & \\multicolumn{2}{c}{Iterations} \\\\\n"
        "\\cmidrule(lr){3-4}\\cmidrule(lr){5-6}\\cmidrule(lr){7-8}\\cmidrule(lr){9-10}"
        "\\cmidrule(lr){11-12}\n"
        " & & largest (\\%) & mean (\\%) & largest (\\%) & mean (\\%) & "
        "largest (\\%) & mean (\\%) & "
        "largest (\\%) & mean (\\%) & alone & with TH", rows))

    # Numbers quoted in the text.
    def diff(variant_a, variant_b, case):
        worst = 0.0
        if case == "i":
            for (m, n, v), e in ci.items():
                if v == variant_a and (m, n, variant_b) in ci:
                    f = ci[(m, n, variant_b)]
                    for k in ("max_abs", "mean_abs"):
                        worst = max(worst, abs(e["points_vs_analytic"][k]
                                               - f["points_vs_analytic"][k]))
        else:
            for (m, n, v, q), e in cii.items():
                if v == variant_a and (m, n, variant_b, q) in cii:
                    f = cii[(m, n, variant_b, q)]
                    for k in ("max_abs", "mean_abs"):
                        worst = max(worst, abs(e["points_vs_gmvp"][k] - f["points_vs_gmvp"][k]))
        return worst

    notes.append("# Numbers of the real Kobayashi problem 3 for the text\n")
    notes.append("Generated by paper_tables_real.py from summary.json. Statistics over "
                 "the 20 distinct points of Table 4 outside the source cube (the paper's old table "
                 "counted (5, 55, 5) twice: 21 values).\n")
    if any(v == "SH" for _, _, v in ci):
        notes.append(f"- SW and SH: same errors to {diff('SW', 'SH', 'i'):.1e} (fraction), "
                     f"both with {args.commit}.")
    notes.append(f"- TH without correction vs TH: errors differ by at most "
                 f"{100 * diff('TU', 'TH', 'i'):.3f} points (case i) and "
                 f"{100 * diff('TU', 'TH', 'ii'):.3f} points (case ii, 16x32).")
    for mesh in ("T1", "T2", "T3"):
        for key, label in ((8, "TH, 512 points"), (0, "TH, volumetric source")):
            e = ci[(mesh, key, "TV" if key == 0 else "TH")]
            bal = e["balance"].get("relative_balance")
            notes.append(f"- {mesh} case i {label}: boxes (m=12) largest "
                         f"{pct(e['boxes_main_vs_integrator']['max_abs'], 2)}%, mean "
                         f"{pct(e['boxes_main_vs_integrator']['mean_abs'], 2)}%; source box "
                         f"{signed(e.get('source_box_vs_integrator'), 2, tex=False)}%; "
                         f"global balance {bal:.1e}; solver {e['execute_seconds']:.0f} s; peak "
                         f"{e['peak_memory_gb']} GB")
    for quad in QUADRATURES:
        c = cii[("T3", 0, "TV", quad)]
        notes.append(f"- T3 case ii {quad}, volumetric source: (5,5,5) "
                     f"{signed(c['point_555_vs_gmvp'], tex=False)}%; largest |rel|/FSD "
                     f"{c['max_abs_rel_over_fsd']:.0f}; solver {c['execute_seconds']:.0f} s")
    for n in NS:
        c = cii[("T3", n, "TH", "24x96")]
        notes.append(f"- T3 case ii 24x96, TH n={n}: largest "
                     f"{pct(c['points_vs_gmvp']['max_abs'], 2)}%,"
                     f" mean {pct(c['points_vs_gmvp']['mean_abs'], 2)}%, (5,5,5) "
                     f"{signed(c['point_555_vs_gmvp'], tex=False)}%")
    notes += notes_sn
    for e in s.get("sn", []):
        if e["case"] == "i":
            notes.append(f"- discrete ordinates alone, case i, {e['mesh']} {e['quadrature']}: "
                         f"largest {pct(e['points_vs_reference']['max_abs'], 2)}%, mean "
                         f"{pct(e['points_vs_reference']['mean_abs'], 2)}%")
    open(args.notes, "w").write("\n".join(notes) + "\n")
    print("\n".join(notes))


if __name__ == "__main__":
    main()
