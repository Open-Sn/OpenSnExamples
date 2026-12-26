#!/usr/bin/env python3
"""Tables of the real Kobayashi problem 3 runs (kobayashi3_real.py, run_kobayashi3_real.sh).

Reads <runs>/<mesh>/*_case_i.json, *_case_ii.json, the uncollided .h5 files (balance) and the
logs, and compares with
  - Table 4 of NEA/NSC/DOC(2000)4: case i analytic, case ii GMVP with its FSD;
  - the reference integrator (kobayashi_reference.py): lines of reference/fields.npz and box
    averages of reference/boxes_b8.json, with the six boxes cut by duct shadows replaced by
    reference/boxes_refined_s4_m6.json;
  - the exact flux of the same n^3 point sources (reference/ps_reference.json, from
    point_source_reference.py): OpenSn minus this is the spatial error alone, this minus the
    analytic value is the source-quadrature error alone.
Statistics over points are over the 20 Table 4 points outside the source cube; the point (5, 5, 5)
is listed apart. Line statistics skip the samples inside the source cube.

Writes <out>/summary.json and Markdown tables <out>/*.md, plus LaTeX tables (booktabs, as the
paper's tables/) <out>/*.tex.

Usage: python3 compare_kobayashi3_real.py --out FOLDER [--runs FOLDER]
       [--detail T3:8:TH] [--detail-ii T3:8:TH:24x96]
"""
import argparse
import glob
import json
import math
import os
import re
import sys

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
# Reference values that do not depend on OpenSn (README: how each file is made).
REFERENCE = os.path.join(HERE, "reference")
# Raw runs of run_kobayashi3_real.sh.
RUNS = os.path.join(os.path.abspath(os.path.expanduser(os.environ.get(
    "HULL_RUNS", os.path.join(os.path.dirname(HERE), "runs")))), "kobayashi_benchmark")
sys.path.insert(0, HERE)
import kobayashi_reference as k  # noqa: E402

POINTS = [tuple(float(c) for c in p) for p, *_ in k.TABLE4]
ANALYTIC = np.array([a for _, a, _, _ in k.TABLE4])
GMVP = np.array([g for _, _, g, _ in k.TABLE4])
FSD = np.array([f for *_, f in k.TABLE4]) / 100.0
OUTSIDE = np.array([not all(c < 10.0 for c in p) for p in POINTS])
LINES = ("line_3A", "line_3B", "line_3C", "centre")
NAME = re.compile(r"k3r_(T\d)_(?:n(\d+)_)?(SW|SH|TH|TU|TV)(?:_ii_(\d+x\d+))?_case_(i|ii)\.json$")
# Run keys TU (TH without the conservation correction) and TV (TH with the volumetric source, no
# point sources: n = 0 in the keys). The manuscript never uses these two keys: see TEX_VARIANT.
# Discrete ordinates alone (mode "sn" of kobayashi3_real.py): k3r_<mesh>_DO_<case>_<quad>.
SN_NAME = re.compile(r"k3r_(T\d)_DO_(i|ii)_(\d+x\d+)_case_(i|ii)\.json$")
TEX_VARIANT = {"SW": "SW", "SH": "SH", "TH": "TH", "TU": "TH without correction",
               "TV": "TH, volumetric source"}


def reference_boxes():
    boxes = {tuple(r["box_center"]): r["value"]
             for r in json.load(open(os.path.join(REFERENCE, "boxes_b8.json")))["rows"]}
    for r in json.load(open(os.path.join(REFERENCE, "boxes_refined_s4_m6.json"))):
        boxes[tuple(r["box_center"])] = r["value"]
    return np.array([boxes[tuple(int(c) for c in p)] for p in POINTS])


def reference_lines():
    d = np.load(os.path.join(REFERENCE, "fields.npz"))
    out = {f"line_{a}": d[f"line_{a}"] for a in ("3A", "3B", "3C")}
    out["centre"] = d["centre"]
    return out


def line_coordinates():
    h = 0.5
    xs, ys = np.arange(h / 2, 60, h), np.arange(h / 2, 100, h)
    pts = {"line_3A": np.stack([np.full_like(ys, 5), ys, np.full_like(ys, 5)], 1),
           "line_3B": np.stack([xs, np.full_like(xs, 55), np.full_like(xs, 5)], 1),
           "line_3C": np.stack([xs, np.full_like(xs, 95), np.full_like(xs, 35)], 1)}
    cl = np.array([(5, 5, 5), (5, 55, 5), (35, 55, 5), (35, 55, 35), (35, 95, 35)], float)
    seg = []
    for a, b in zip(cl[:-1], cl[1:]):
        length = np.linalg.norm(b - a)
        s = np.arange(0.125, length, 0.25)
        seg.append(a + np.outer(s / length, b - a))
    pts["centre"] = np.concatenate(seg)
    return pts


def stats(values, reference, mask=None):
    v, r = np.asarray(values, float), np.asarray(reference, float)
    rel = v / r - 1.0
    if mask is not None:
        rel = rel[mask]
    rel = rel[np.isfinite(rel)]
    if rel.size == 0:
        return None
    return {"max_abs": float(np.abs(rel).max()), "mean_abs": float(np.abs(rel).mean()),
            "min": float(rel.min()), "max": float(rel.max())}


def uncollided_balance(h5_path):
    try:
        import h5py
        with h5py.File(h5_path, "r") as f:
            a = {key: float(f.attrs[key]) for key in ("production", "removal", "out-flow",
                                                      "source strength") if key in f.attrs}
        a["relative_balance"] = (a["production"] - a["removal"] - a["out-flow"]) / a["production"]
        return a
    except Exception as error:  # noqa: BLE001
        return {"error": str(error)}


def log_info(log_path):
    info = {}
    if not os.path.exists(log_path):
        return info
    text = open(log_path, errors="replace").read()
    m = re.findall(r"Total peak host memory usage: ([\d.]+) GB", text)
    if m:
        info["peak_memory_gb"] = float(m[-1])
    m = re.findall(r"SolverExecuteSeconds=([\d.]+)", text)
    if m:
        info["execute_seconds"] = float(m[-1])
    its = re.findall(r"WGS groups \[0-0\] iteration = (\d+)", text)
    if its:
        info["gmres_iterations"] = max(int(i) for i in its)
    # Balance table of the discrete-ordinates solver (compute_balance=True): "name = value"
    # lines after "Balance table"; the last table of the log.
    blocks = text.split("Balance table")
    if len(blocks) > 1:
        table = {}
        for line in blocks[-1].splitlines()[1:12]:
            mm = re.match(r"\s*(.+?)\s*=\s*([-+0-9.eE]+)\s*$", line)
            if mm:
                table[mm.group(1)] = float(mm.group(2))
            elif table and not line.strip():
                break
        info["balance_table"] = table
    return info


def load(root):
    runs = {"i": {}, "ii": {}, "sn": {}}
    for path in sorted(glob.glob(os.path.join(root, "T*", "*_case_*.json"))):
        m = SN_NAME.search(os.path.basename(path))
        if m:
            mesh, case, quad, _ = m.groups()
            data = json.load(open(path))
            data["log"] = log_info(path.rsplit("_case_", 1)[0] + ".log")
            runs["sn"][(mesh, case, quad)] = data
            continue
        m = NAME.search(os.path.basename(path))
        if not m:
            continue
        mesh, n, variant, quad, case = m.groups()
        n = n or 0
        data = json.load(open(path))
        prefix = path.rsplit("_case_", 1)[0]
        data["log"] = log_info(prefix + ".log")
        if case == "i":
            data["balance"] = uncollided_balance(prefix + ".h5")
            runs["i"][(mesh, int(n), variant)] = data
        else:
            runs["ii"][(mesh, int(n), variant, quad)] = data
    return runs


def md_table(header, rows):
    lines = ["| " + " | ".join(header) + " |", "|" + "---|" * len(header)]
    lines += ["| " + " | ".join(str(c) for c in row) + " |" for row in rows]
    return "\n".join(lines) + "\n"


def tex_table(header, rows, align):
    out = ["% Written by compare_kobayashi3_real.py. Do not edit.",
           f"\\begin{{tabular}}{{{align}}}",
           "\\toprule", " & ".join(header) + " \\\\", "\\midrule"]
    out += [" & ".join(str(c) for c in row) + " \\\\" for row in rows]
    out += ["\\bottomrule", "\\end{tabular}"]
    return "\n".join(out) + "\n"


def pct(x, digits=2):
    return "--" if x is None else f"{100 * x:.{digits}f}"


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--runs", default=RUNS)
    parser.add_argument("--out", required=True)
    parser.add_argument("--ps", default=os.path.join(REFERENCE, "ps_reference.json"))
    parser.add_argument("--detail", default="T3:8:TH", help="mesh:n:variant of the per-point table")
    parser.add_argument("--detail-ii", default="T3:8:TH:24x96")
    args = parser.parse_args()
    os.makedirs(args.out, exist_ok=True)
    runs = load(args.runs)
    ps_path = args.ps
    ps = json.load(open(ps_path)) if os.path.exists(ps_path) else {}
    ref_boxes = reference_boxes()
    ref_lines = reference_lines()
    coords = line_coordinates()
    line_mask = {name: ~np.all(coords[name] < 10.0, axis=1) for name in LINES}
    summary = {"case_i": [], "case_ii": [], "point_source_quadrature": []}

    # Source quadrature alone: exact flux of the n^3 point sources against the analytic values.
    rows = []
    for n in sorted(ps, key=int):
        v = np.array([np.nan if x is None else x for x in ps[n]["points"]])
        s = stats(v, ANALYTIC, OUTSIDE)
        b = stats([np.nan if x is None else x for x in ps[n]["boxes_m8"]], ref_boxes, OUTSIDE)
        centre = v[~OUTSIDE][0] / ANALYTIC[~OUTSIDE][0] - 1 if np.isfinite(v[~OUTSIDE][0]) else None
        summary["point_source_quadrature"].append({"n": int(n), "points": s, "boxes_m8": b,
                                                   "point_555": centre})
        rows.append([n, pct(s["max_abs"]), pct(s["mean_abs"]), pct(centre),
                     pct(b and b["max_abs"])])
    if rows:
        open(os.path.join(args.out, "point_source_quadrature.md"), "w").write(
            "Exact flux of the n^3 point sources vs case i analytic "
            "(source quadrature error only), %\n\n"
            + md_table(["n", "max abs rel (20 pts)", "mean abs rel", "(5,5,5)",
                        "boxes m8 max abs rel"], rows))

    # Case i.
    rows, tex_rows = [], []
    for (mesh, n, variant), d in sorted(runs["i"].items()):
        pv = np.array(d["points"])
        e = {"mesh": mesh, "n": n, "variant": variant, "ranks": d["meta"]["ranks"],
             "num_sources": d["meta"]["num_sources"],
             "execute_seconds": d["meta"]["execute_seconds"],
             "peak_memory_gb": d["log"].get("peak_memory_gb"),
             "balance": d["balance"],
             "points_vs_analytic": stats(pv, ANALYTIC, OUTSIDE),
             "point_555_vs_analytic": float(pv[~OUTSIDE][0] / ANALYTIC[~OUTSIDE][0] - 1)}
        if str(n) in ps:
            psv = np.array([np.nan if x is None else x for x in ps[str(n)]["points"]])
            e["points_vs_point_sources"] = stats(pv, psv, OUTSIDE)
            e["lines_vs_point_sources"] = {
                name: stats(d[name], [np.nan if x is None else x for x in ps[str(n)][name]],
                            line_mask[name]) for name in LINES}
        e["lines_vs_integrator"] = {name: stats(d[name], ref_lines[name], line_mask[name])
                                    for name in LINES}
        for m in (4, 8, 12):
            if f"boxes_m{m}" in d:
                e[f"boxes_m{m}_vs_integrator"] = stats(d[f"boxes_m{m}"], ref_boxes, OUTSIDE)
        main = "boxes_m12" if "boxes_m12" in d else "boxes_m8"
        e["boxes_main"] = main
        e["boxes_main_vs_integrator"] = stats(d[main], ref_boxes, OUTSIDE)
        if "boxes_m8" in d and main != "boxes_m8":
            e["boxes_sampling_m8_vs_main"] = stats(d["boxes_m8"], d[main])
        if "source_box_cells_average" in d:
            e["source_box_cells_average"] = d["source_box_cells_average"]
            e["source_box_vs_integrator"] = d["source_box_cells_average"] / ref_boxes[0] - 1
        summary["case_i"].append(e)
        p, l3, b8 = e["points_vs_analytic"], e["lines_vs_integrator"], e["boxes_main_vs_integrator"]
        sp = e.get("points_vs_point_sources")
        bal = d["balance"].get("relative_balance")
        rows.append([mesh, n, variant, pct(p["max_abs"]), pct(p["mean_abs"]),
                     pct(e["point_555_vs_analytic"]), pct(sp and sp["max_abs"]),
                     pct(l3["centre"]["max_abs"]), pct(b8["max_abs"]), pct(b8["mean_abs"]),
                     pct(e.get("source_box_vs_integrator")),
                     "--" if bal is None else f"{bal:.1e}",
                     f"{e['execute_seconds']:.1f}", e["peak_memory_gb"] or "--"])
        tex_rows.append([mesh, n, variant, pct(p["max_abs"], 1), pct(p["mean_abs"], 1),
                         pct(sp and sp["max_abs"], 1), pct(b8["max_abs"], 1),
                         f"{e['execute_seconds']:.0f}"])
    if rows:
        header = ["mesh", "n", "variant", "max abs rel vs Table 4 (%)", "mean abs rel (%)",
                  "(5,5,5) (%)", "max abs rel vs point sources (%)", "centreline max abs rel (%)",
                  "boxes max abs rel (%)", "boxes mean abs rel (%)", "source box (cells) (%)",
                  "balance",
                  "solver (s)", "peak mem (GB)"]
        open(os.path.join(args.out, "case_i.md"), "w").write(
            "Case i (uncollided = total) against Table 4 (analytic) and the integrator\n\n"
            + md_table(header, rows))
        open(os.path.join(args.out, "case_i.tex"), "w").write(tex_table(
            ["Mesh", "$n$", "Variant", "largest (\\%)", "mean (\\%)", "spatial (\\%)",
             "boxes (\\%)", "Solver (s)"], tex_rows, "lrlrrrrr"))

    # Case ii.
    rows, tex_rows = [], []
    for (mesh, n, variant, quad), d in sorted(runs["ii"].items(),
                                              key=lambda kv: (kv[0][0], kv[0][1], kv[0][2],
                                                              int(kv[0][3].split("x")[0]))):
        pv = np.array(d["points"])
        rel = pv / GMVP - 1.0
        e = {"mesh": mesh, "n": n, "variant": variant, "quadrature": quad,
             "ranks": d["meta"]["ranks"], "execute_seconds": d["meta"]["execute_seconds"],
             "peak_memory_gb": d["log"].get("peak_memory_gb"),
             "gmres_iterations": d["log"].get("gmres_iterations"),
             "balance_table": d["log"].get("balance_table"),
             "points_vs_gmvp": stats(pv, GMVP, OUTSIDE),
             "point_555_vs_gmvp": float(rel[~OUTSIDE][0]),
             "max_abs_rel_over_fsd": float(np.abs(rel[OUTSIDE] / FSD[OUTSIDE]).max())}
        if (mesh, n, variant) in runs["i"]:
            unc = np.array(runs["i"][(mesh, n, variant)]["points"])
            e["collided_fraction_points"] = [float(1 - u / t) for u, t in zip(unc, pv)]
        summary["case_ii"].append(e)
        p = e["points_vs_gmvp"]
        rows.append([mesh, n, variant, quad, pct(p["max_abs"]), pct(p["mean_abs"]),
                     pct(e["point_555_vs_gmvp"]), f"{e['max_abs_rel_over_fsd']:.0f}",
                     e["gmres_iterations"] or "--", f"{e['execute_seconds']:.1f}",
                     e["peak_memory_gb"] or "--"])
        tex_rows.append([mesh, n, variant, quad.replace("x", "$\\times$"), pct(p["max_abs"], 1),
                         pct(p["mean_abs"], 1), pct(e["point_555_vs_gmvp"], 1),
                         f"{e['execute_seconds']:.0f}"])
    if rows:
        header = ["mesh", "n", "uncollided", "quadrature", "max abs rel vs GMVP (%)",
                  "mean abs rel (%)", "(5,5,5) (%)", "max abs rel/FSD", "GMRES its", "solver (s)",
                  "peak mem (GB)"]
        open(os.path.join(args.out, "case_ii.md"), "w").write(
            "Case ii (total flux) against Table 4 (GMVP)\n\n" + md_table(header, rows))
        open(os.path.join(args.out, "case_ii.tex"), "w").write(tex_table(
            ["Mesh", "$n$", "Uncollided", "Quadrature", "largest (\\%)", "mean (\\%)",
             "$(5,5,5)$ (\\%)", "Solver (s)"], tex_rows, "lrllrrrr"))

    # Per-point tables of one run of each case.
    mesh, n, variant = args.detail.split(":")
    d = runs["i"].get((mesh, int(n), variant))
    if d:
        psv = ps.get(n, {}).get("points")
        rows = []
        bm = "boxes_m12" if "boxes_m12" in d else "boxes_m8"
        for i, p in enumerate(POINTS):
            rows.append([p, f"{ANALYTIC[i]:.5e}", f"{d['points'][i]:.5e}",
                         f"{d['points'][i] / ANALYTIC[i] - 1:+.2e}",
                         "--" if not psv or psv[i] is None else f"{psv[i] / ANALYTIC[i] - 1:+.2e}",
                         f"{ref_boxes[i]:.5e}", f"{d[bm][i]:.5e}",
                         f"{d[bm][i] / ref_boxes[i] - 1:+.2e}", f"{d['boxes_m8'][i]:.5e}"])
        open(os.path.join(args.out, f"case_i_points_{mesh}_n{n}_{variant}.md"), "w").write(
            f"Case i, {mesh}, n = {n}, {variant}\n\n" + md_table(
                ["point", "Table 4 analytic", "OpenSn", "rel", "point sources exact rel",
                 "box ref (integrator)", f"box OpenSn {bm[6:]}", "box rel", "box OpenSn m8"],
                rows) + ("" if "source_box_cells_average" not in d else
                         f"\nSource box from the cells (exact for the FE field): "
                         f"{d['source_box_cells_average']:.5e} (integrator {ref_boxes[0]:.5e}, "
                         f"rel {d['source_box_cells_average'] / ref_boxes[0] - 1:+.2e})\n"))
    mesh, n, variant, quad = args.detail_ii.split(":")
    d = runs["ii"].get((mesh, int(n), variant, quad))
    if d:
        rows = [[p, f"{GMVP[i]:.5e}", f"{100 * FSD[i]:.3f}", f"{d['points'][i]:.5e}",
                 f"{d['points'][i] / GMVP[i] - 1:+.2e}",
                 f"{(d['points'][i] / GMVP[i] - 1) / FSD[i]:+.1f}"] for i, p in enumerate(POINTS)]
        open(os.path.join(args.out, f"case_ii_points_{mesh}_n{n}_{variant}_{quad}.md"), "w").write(
            f"Case ii, {mesh}, n = {n}, uncollided {variant}, {quad}\n\n" + md_table(
                ["point", "GMVP", "FSD (%)", "OpenSn", "rel", "rel/FSD"], rows))

    # Discrete ordinates alone.
    summary["sn"] = []
    rows = []
    for (mesh, case, quad), d in sorted(runs["sn"].items(),
                                        key=lambda kv: (kv[0][0], kv[0][1],
                                                        int(kv[0][2].split("x")[0]))):
        pv = np.array(d["points"])
        reference = ANALYTIC if case == "i" else GMVP
        e = {"mesh": mesh, "case": case, "quadrature": quad, "ranks": d["meta"]["ranks"],
             "execute_seconds": d["meta"]["execute_seconds"],
             "peak_memory_gb": d["log"].get("peak_memory_gb"),
             "gmres_iterations": d["log"].get("gmres_iterations"),
             "balance_table": d["log"].get("balance_table"),
             "points_vs_reference": stats(pv, reference, OUTSIDE),
             "point_555_vs_reference": float(pv[~OUTSIDE][0] / reference[~OUTSIDE][0] - 1)}
        if case == "i":
            e["lines_vs_integrator"] = {name: stats(d[name], ref_lines[name], line_mask[name])
                                        for name in LINES}
        summary["sn"].append(e)
        p = e["points_vs_reference"]
        rows.append([mesh, case, quad, pct(p["max_abs"]), pct(p["mean_abs"]),
                     pct(e["point_555_vs_reference"]), e["gmres_iterations"] or "--",
                     f"{e['execute_seconds']:.1f}", e["peak_memory_gb"] or "--"])
    if rows:
        open(os.path.join(args.out, "sn_alone.md"), "w").write(
            "Discrete ordinates alone (volumetric source, no uncollided flux) against Table 4 "
            "(case i analytic, case ii GMVP)\n\n" + md_table(
                ["mesh", "case", "quadrature", "max abs rel (%)", "mean abs rel (%)",
                 "(5,5,5) (%)", "GMRES its", "solver (s)", "peak mem (GB)"], rows))

    json.dump(summary, open(os.path.join(args.out, "summary.json"), "w"), indent=1)
    print(f"{len(runs['i'])} case i runs, {len(runs['ii'])} case ii runs -> {args.out}")
    for name in sorted(os.listdir(args.out)):
        if name.endswith(".md"):
            print("\n" + open(os.path.join(args.out, name)).read())


if __name__ == "__main__":
    main()
