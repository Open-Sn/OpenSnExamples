#!/usr/bin/env python3
"""Writes the LaTeX tables of the manuscript from the reduced data of the campaign.

usage: make_paper_tables.py --commit HASH

Reads data/<set>_<commit>/ and writes tables/*.tex. Each file is a complete `tabular`
environment (booktabs rules) to be \\input inside a `table` float, and starts with a comment
that names the data folder, hence the OpenSn commit, it was written from. A table is skipped
when its data folder does not exist yet. Times are written only for cases that met the
timing rule; other times appear as "--".
"""

import argparse
import csv
import json
import os
import re

HERE = os.path.dirname(os.path.abspath(__file__))
REPO = os.path.dirname(HERE)
TABLES = os.path.join(REPO, "tables")
DOG_LEG_MESHES = ["T1", "T1r", "T1rr", "T2", "T3", "T3r", "K1", "K2", "P"]
# Names of the dog-leg meshes in the paper. The data keep the names of the campaign, in which
# the uniform refinement of T2 is T3 (it is a mesh of the OpenSn test suite) and that of T3 is
# T3r. write() replaces them in every cell of every table.
PAPER_MESH = {"T3": "T2r", "T3r": "T2rr"}
# The two meshes of the earlier paper are given in the supplementary material only.
EARLIER_MESHES = ("K1", "K2")
CAMPAIGN_MESH = re.compile(r"(?<![A-Za-z0-9_])(T3r|T3)(?![A-Za-z0-9_])")
# Chamber meshes: uniform in the wall, the shield and the ports (h<size>), then refined along
# the ports and the edges of their beams (h<size>p<size there>).
CHAMBER_MESHES = ["h10", "h7", "h5", "h10p5", "h10p3", "h10p2", "h5p2"]
# Names of the variants in the paper. The data keep the letters of the campaign: A sweep with
# the cell walk, B sweep with the hull, W every cell traced with the cell walk, C every cell
# traced with the hull, U as C without the conservation correction.
VARIANT = {"A": "SW", "B": "SH", "W": "TW", "C": "TH", "U": "TH without correction"}
# The paper compares SW, TW and TH since 2026-12-13 (author's decision): the cases of SH, the
# sweep with the hull in the near-source region, stay in the data and are left out of every
# table. The tag with-SH of this repository holds the paper and the tables with SH.
OMITTED = ("B",)
ORDER = "ABWCU"


def sci(value, digits=2):
    """A number as a LaTeX mantissa and power of ten."""
    if value is None or value == "":
        return "--"
    value = float(value)
    if value == 0.0:
        return "$0$"
    mantissa, exponent = f"{value:.{digits}e}".split("e")
    return f"${mantissa}\\times10^{{{int(exponent)}}}$"


def integer(value):
    return "--" if value in (None, "") else f"{int(value):,}".replace(",", "{,}")


def seconds(record, value=None):
    """A time of a case, only if the case met the timing rule."""
    if not record["timing_rule_met"]:
        return "--"
    value = record["solver_seconds"] if value is None else value
    return "--" if value is None else f"{value:.2f}"


TRACING_PHASES = ("Ray tracing", "Conservation correction")


def traced(record):
    """Ray tracing and conservation correction together.

    On one process, the sum of the two phases. On several processes the phase times are those
    of rank 0, one of the fastest ranks in the ray tracing (the slowest rank takes 1.3 to 1.6
    times the mean), and the slowest rank sets the time of the run. So on several processes the
    column is the solver time minus the other phases logged by rank 0: it includes the waits of
    rank 0 for the slowest rank, and it is within 2 to 3% of the slowest rank's tracing and
    correction where both were measured."""
    phases = record["phase_times"]
    if record["ranks"] == 1:
        return phases["Ray tracing"] + phases["Conservation correction"]
    return record["solver_seconds"] - sum(value or 0.0 for phase, value in phases.items()
                                          if phase not in TRACING_PHASES)


def tracing_cells(record):
    """The two cells "ray tracing" and "correction" of a row: apart on one rank, merged into
    their sum on several ranks."""
    phases = record["phase_times"]
    if record["ranks"] == 1:
        return [seconds(record, phases["Ray tracing"]),
                seconds(record, phases["Conservation correction"])]
    return [f"\\multicolumn{{2}}{{c}}{{{seconds(record, traced(record))}}}"]


def fixed(value, digits):
    return "--" if value is None else f"{value:.{digits}f}"


def write(name, header, columns, rows, source):
    lines = [f"% Written by scripts/make_paper_tables.py from {source}. Do not edit.",
             f"\\begin{{tabular}}{{{columns}}}", "\\toprule", header + " \\\\", "\\midrule"]
    previous = None
    for group, cells in rows:
        if previous is not None and group != previous:
            lines.append("\\addlinespace")
        previous = group
        cells = [CAMPAIGN_MESH.sub(lambda m: PAPER_MESH[m.group(1)], c) for c in cells]
        lines.append(" & ".join(cells) + " \\\\")
    lines += ["\\bottomrule", "\\end{tabular}", ""]
    path = os.path.join(TABLES, name)
    open(path, "w").write("\n".join(lines))
    print("wrote", os.path.relpath(path, REPO))


def read_csv(path):
    with open(path) as file:
        return list(csv.DictReader(file))


def cube_tables(data, source):
    rows = read_csv(os.path.join(data, "convergence.csv"))
    names = {"pne": "Tetrahedra", "hex": "Hexahedra, uniform",
             "hexg": "Hexahedra, graded", "prism": "Prisms"}
    table = []
    for family, name in names.items():
        a = [r for r in rows if r["family"] == family and r["strategy"] == "A"]
        c = [r for r in rows if r["family"] == family and r["strategy"] == "C"]
        # TH without the correction (strategy U, tetrahedra only) is not tabulated: its errors
        # are those of TH to three digits, which the text says.
        for ra, rc in zip(a, c):
            published = ra["published_relative_l2"]
            table.append((family, [
                name if ra is a[0] else "", integer(ra["bulk_cells"]),
                sci(published, 3) if published != "nan" else "--",
                sci(ra["relative_l2_bulk"], 3), ra["order_from_previous_mesh"][:4] or "--",
                sci(rc["relative_l2_bulk"], 3), rc["order_from_previous_mesh"][:4] or "--"]))
    write("cube_convergence.tex",
          "Mesh & Cells & Published & \\multicolumn{2}{c}{SW} & "
          "\\multicolumn{2}{c}{TH} \\\\\n"
          "\\cmidrule(lr){4-5}\\cmidrule(lr){6-7}\n"
          " & & & error & order & error & order",
          "lrrrrrr", table, source)


def dog_leg_tables(data, source):
    cases = json.load(open(os.path.join(data, "cases.json")))
    single = [r for r in cases if r["groups"] == 1 and r["set"] in ("dogleg", "nested")]

    def find(mesh, strategy, ranks=None):
        return next((r for r in single if r["mesh"] == mesh and r["strategy"] == strategy
                     and (ranks is None or r["ranks"] == ranks)), None)

    meshes = [m for m in DOG_LEG_MESHES if find(m, "C") and m not in EARLIER_MESHES]

    # The number of cells integrated over direction (exact_neighbor_cells: 16 to 28 on the
    # tetrahedral meshes, 4 on P) is given in the text, not in the table.
    rows = []
    for mesh in meshes:
        a, c = find(mesh, "A"), find(mesh, "C")
        rows.append((mesh, [mesh, integer(c["num_cells"]), c["cell_type"],
                            f"{c['mean_edge']:.2f}" if "mean_edge" in c else "--",
                            integer(c["hull_triangles"]),
                            f"{c['hull_triangles'] / c['num_cells']:.2f}",
                            integer(a["traced_cells"]) if a else "--"]))
    write("dogleg_meshes.tex",
          "Mesh & Cells & Cell type & $h$ (cm) & Hull triangles & Triangles per cell & "
          "Near-source cells (SW)",
          "llrrrrr", rows, source)

    # Supplementary material: the two meshes of the earlier paper, errors and times together.
    rows = []
    for mesh in EARLIER_MESHES:
        for strategy in ("A", "C"):
            r = find(mesh, strategy)
            if r is None:
                continue
            l2 = r.get("relative_l2", {})
            quantiles = r.get("cell_error_quantiles", {})
            line = r.get("lineout")
            rows.append((mesh, [
                mesh, integer(r["num_cells"]), VARIANT[strategy],
                sci(l2.get("outside_source_region")), sci(l2.get("duct")),
                sci(l2.get("shield")), sci(quantiles.get("q50")),
                f"{100 * line['max_relative_error_outside_source_region']:.1f}\\%"
                if line else "--",
                str(r["ranks"]), seconds(r)]))
    write("dogleg_earlier_meshes.tex",
          "Mesh & Cells & Variant & \\multicolumn{3}{c}{Relative $L^2$ error} & "
          "Median cell error & Largest centerline error & Processes & Solver (s) \\\\\n"
          "\\cmidrule(lr){4-6}\n"
          " & & & outside source region & duct & shield & & &",
          "lrlrrrrrrr", rows, source)

    rows = []
    for mesh in meshes:
        for strategy, label in (("A", "SW"), ("C", "TH"), ("U", VARIANT["U"])):
            r = find(mesh, strategy)
            if r is None:
                continue
            l2 = r.get("relative_l2", {})
            quantiles = r.get("cell_error_quantiles", {})
            share = r.get("squared_error_share", {})
            line = r.get("lineout")
            rows.append((mesh, [
                mesh, label, sci(l2.get("outside_source_region")), sci(l2.get("duct")),
                sci(l2.get("shield")), sci(quantiles.get("q50")), sci(quantiles.get("q95")),
                f"{100 * share['worst_1_percent']:.0f}\\%" if share else "--",
                f"{100 * line['max_relative_error_outside_source_region']:.1f}\\%"
                if line else "--",
                f"{line['max_outside_source_region_at_s']:.0f}" if line else "--"]))
    write("dogleg_accuracy.tex",
          "Mesh & Variant & \\multicolumn{3}{c}{Relative $L^2$ error} & "
          "\\multicolumn{2}{c}{Cell error} & Error in worst 1\\% & "
          "\\multicolumn{2}{c}{Largest centerline error} \\\\\n"
          "\\cmidrule(lr){3-5}\\cmidrule(lr){6-7}\\cmidrule(lr){9-10}\n"
          " & & outside source region & duct & shield & median & 95th percentile & of cells & "
          "value & at $s$ (cm)",
          "llrrrrrrrr", rows, source)

    rows = []
    for mesh in meshes:
        cells = {}
        for strategy in ("A", "C", "U"):
            r = find(mesh, strategy)
            if r is None:
                continue
            corrected = r["alpha_min"] is not None
            cells[strategy] = (r, [
                mesh, VARIANT[strategy], fixed(r["alpha_min"], 4),
                fixed(r["alpha_max"], 4),
                integer(r["alpha_count_above_1_percent"]) if corrected else "--",
                sci(r["max_traced_residual"], 1), sci(r["max_swept_residual"], 1),
                sci(abs(r["conservation_error"]), 1),
                integer(r["negative_nodes_outside_source_region"]), integer(r["num_nodes"])])
        rows.extend((mesh, line) for _, line in cells.values())
    write("dogleg_conservation.tex",
          "Mesh & Variant & $\\alpha_{\\min}$ & $\\alpha_{\\max}$ & "
          "Cells with $|\\alpha-1|>1\\%$ & \\multicolumn{2}{c}{Largest cell residual} & "
          "Global balance & \\multicolumn{2}{c}{Negative nodal fluxes} \\\\\n"
          "\\cmidrule(lr){6-7}\\cmidrule(lr){9-10}\n"
          " & & & & & traced & swept & & outside source region & nodes",
          "llrrrrrrrr", rows, source)

    # Wall time and memory of the one-group cases on one rank and on 16, one thread; the other
    # combinations of ranks and threads are in the scaling table.
    rows = []
    timed = [r for r in cases if r["groups"] == 1 and r["set"] != "multigroup"
             and r["threads"] == 1 and r["ranks"] in (1, 16)
             and r["mesh"] not in EARLIER_MESHES and r["strategy"] not in OMITTED]
    order = {m: i for i, m in enumerate(DOG_LEG_MESHES)}
    for r in sorted(timed, key=lambda r: (order[r["mesh"]], ORDER.index(r["strategy"]),
                                          r["ranks"] * r["threads"], r["threads"])):
        t = r["phase_times"]
        rows.append((r["mesh"], [
            r["mesh"], VARIANT[r["strategy"]], str(r["ranks"]), seconds(r),
            seconds(r, t["Material hull"]), *tracing_cells(r), seconds(r, t["Bulk sweep"]),
            seconds(r, t["Balance and moments"]),
            f"{r['peak_memory_gb']:.2f}"]))
    write("dogleg_timing.tex",
          "Mesh & Variant & Processes & Solver & Hull & Ray tracing & Correction & "
          "Bulk sweep & Balance and moments & Peak memory (GB)",
          "llrrrrrrrr", rows, source)


def percent(value, digits=1):
    return "--" if value in (None, "") else f"{100.0 * float(value):.{digits}f}"


def blocks_tables(data, source):
    rows = read_csv(os.path.join(data, "blocks.csv"))

    def find(b, strategy, ranks):
        return next((r for r in rows if r["cubes_side_cm"] == b and r["strategy"] == strategy
                     and r["ranks"] == str(ranks)), None)

    def time(row, key="solver_seconds"):
        return f"{float(row[key]):.1f}" if row and row["timing_rule_met"] == "yes" else "--"

    table = []
    for b in ("24", "12", "6", "3", "2", "1", "0"):
        c, c16, w, u16 = find(b, "C", 1), find(b, "C", 16), find(b, "W", 1), find(b, "U", 16)
        if c is None:
            continue
        name = {"24": "24 (one material)", "0": "each cell at random"}.get(b, b)
        table.append((0, [name, integer(c["hull_triangles"]),
                          f"{float(c['hull_triangles_per_cell']):.2f}",
                          time(c, "ray_tracing_seconds"),
                          time(c), time(c16), time(u16), time(w),
                          sci(c["relative_l2"]) if c["relative_l2"] else "--",
                          sci(u16["relative_l2"]) if u16 and u16["relative_l2"] else "--",
                          f"{float(c['alpha_min']):.3f}", f"{float(c['alpha_max']):.3f}"]))
    write("blocks_cost.tex",
          "Side of the material cubes (cm) & \\multicolumn{2}{c}{Hull triangles} & "
          "\\multicolumn{4}{c}{TH, time (s)} & TW & "
          "\\multicolumn{2}{c}{Relative $L^2$ error} & $\\alpha_{\\min}$ & "
          "$\\alpha_{\\max}$ \\\\\n"
          "\\cmidrule(lr){2-3}\\cmidrule(lr){4-7}\\cmidrule(lr){9-10}\n"
          " & number & per cell & ray tracing, 1 process & solver, 1 process & "
          "solver, 16 processes & "
          "without correction, 16 processes & solver, 1 process (s) & TH & without correction & &",
          "lrrrrrrrrrrr", table, source)


def kobayashi3_tables(data, source):
    cases = json.load(open(os.path.join(data, "cases.json")))
    solves = [r for r in cases if r["mode"] != "uncollided"]

    def find(mode, strategy, quadrature):
        return next((r for r in solves if r["mode"] == mode and r["strategy"] == strategy
                     and r["quadrature"] == quadrature), None)

    table = []
    for quadrature in sorted({r["quadrature"] for r in solves},
                             key=lambda q: int(q.split("x")[0])):
        sn, a, c = (find("sn", None, quadrature), find("collided", "A", quadrature),
                    find("collided", "C", quadrature))
        cells = [quadrature.replace("x", "$\\times$"), integer(sn["directions"])]
        for r in (sn, a, c):
            cells += [percent(r["max_relative_error"]), percent(r["mean_relative_error"])]
        cells += [str(sn["gmres_iterations"]), str(c["gmres_iterations"])]
        table.append((0, cells))
    # Since 49d968252 Table tab:k3-points comes from the study of the benchmark's source
    # (kobayashi_benchmark/paper_tables_real.py); this set holds the uncollided flux only.
    if solves:
        write("kobayashi3_points.tex",
              "Quadrature & Directions & \\multicolumn{2}{c}{Discrete ordinates alone} & "
              "\\multicolumn{2}{c}{With the uncollided flux of SW} & "
              "\\multicolumn{2}{c}{With the uncollided flux of TH} & "
              "\\multicolumn{2}{c}{Iterations} \\\\\n"
              "\\cmidrule(lr){3-4}\\cmidrule(lr){5-6}\\cmidrule(lr){7-8}\\cmidrule(lr){9-10}\n"
              " & & largest (\\%) & mean (\\%) & largest (\\%) & mean (\\%) & largest (\\%) & "
              "mean (\\%) & alone & with TH",
              "lrrrrrrrrr", table, source)

    table = []
    for r in (r for r in cases if r["mode"] == "uncollided" and r["strategy"] not in OMITTED):
        t = r["phase_times"]
        # The phases are timed on the first rank, which waits for the others in the first
        # collective step after the image sources: on several ranks only the sum of the
        # last three phases is reported.
        last = [t["Image sources"], t["Balance and moments"], t["Output"]]
        last = ([seconds(r, value) for value in last] if r["ranks"] == 1 else
                [f"\\multicolumn{{3}}{{c}}{{{seconds(r, sum(last))}}}"])
        table.append((0, [VARIANT[r["strategy"]], str(r["ranks"]), str(r["threads"]),
                          seconds(r), *tracing_cells(r),
                          seconds(r, t["Bulk sweep"]), *last,
                          sci(abs(r["conservation_error"]), 1)]))
    write("kobayashi3_uncollided.tex",
          "Variant & Processes & Threads & Solver (s) & Ray tracing & Correction & Bulk sweep & "
          "Image sources & Balance and moments & Output & Global balance",
          "lrrrrrrrrrr", table, source)


def chamber_tables(data, source):
    cases = json.load(open(os.path.join(data, "cases.json")))
    meshes = [m for m in CHAMBER_MESHES if any(r["mesh"] == m for r in cases)]

    def size(mesh):
        """Cell size of a mesh as printed: "10", or "10 / 3" when refined at the ports."""
        return mesh[1:].replace("p", " / ")

    def find(mesh, strategy):
        return next((r for r in cases if r["mesh"] == mesh and r["strategy"] == strategy), None)

    table = []
    for mesh in meshes:
        c = find(mesh, "C")
        table.append((0, [size(mesh), integer(c["cells"]), integer(c["hull_triangles"]),
                          f"{c['hull_triangles'] / c['cells']:.2f}",
                          integer(c["cells_cut_by_a_beam_edge"]), f"{c['alpha_min']:.3f}",
                          f"{c['alpha_max']:.3f}", integer(c["alpha_count_above_1_percent"]),
                          integer(c["alpha_count_above_1_percent_cut"]),
                          integer(c["alpha_count_above_10_percent"])]))
    write("chamber_meshes.tex",
          "Cell size (cm), wall / beam edges & Cells & Hull triangles & per cell & "
          "Cells cut by a beam edge & "
          "$\\alpha_{\\min}$ & $\\alpha_{\\max}$ & \\multicolumn{3}{c}{Cells corrected (TH)} \\\\\n"
          "\\cmidrule(lr){8-10}\n"
          " & & & & & & & by more than 1\\% & of which cut & by more than 10\\%",
          "rrrrrrrrrr", table, source)

    table = []
    for mesh in meshes:
        for strategy, label in (("A", "SW"), ("C", "TH"), ("U", VARIANT["U"])):
            r = find(mesh, strategy)
            if r is None:
                continue
            regions = r["regions"]
            table.append((mesh, [
                size(mesh), label, *[sci(regions[k]["relative_l2"]) for k in
                                     ("chamber", "wall", "shield", "air")],
                sci(regions["shield_not_cut"]["relative_l2"]),
                sci(regions["air_not_cut"]["relative_l2"]),
                integer(regions["all"]["negative_nodes"])]))
    write("chamber_accuracy.tex",
          "Cell size (cm) & Variant & \\multicolumn{4}{c}{Relative $L^2$ error} & "
          "\\multicolumn{2}{c}{Cells not cut by a beam edge} & Negative nodal fluxes \\\\\n"
          "\\cmidrule(lr){3-6}\\cmidrule(lr){7-8}\n"
          " & & chamber & wall & shield & air & shield & air &",
          "rlrrrrrrr", table, source)

    table = []
    for r in sorted((r for r in cases if r["strategy"] not in OMITTED),
                    key=lambda r: (meshes.index(r["mesh"]), ORDER.index(r["strategy"]),
                                   r["ranks"])):
        t = r["phase_times"]
        table.append((r["mesh"], [
            size(r["mesh"]), VARIANT[r["strategy"]], str(r["ranks"]), seconds(r),
            seconds(r, t["Material hull"]), *tracing_cells(r), seconds(r, t["Bulk sweep"]),
            seconds(r, t["Balance and moments"]), f"{r['peak_memory_gb']:.1f}"]))
    write("chamber_timing.tex",
          "Cell size (cm) & Variant & Processes & Solver (s) & Hull & Ray tracing & Correction & "
          "Bulk sweep & Balance and moments & Peak memory (GB)",
          "rlrrrrrrrr", table, source)


def cost_tables(data, source):
    """Multigroup cost and the ranks and threads of strategy C, from the dog-leg data."""
    cases = json.load(open(os.path.join(data, "cases.json")))
    table = []
    multigroup = [r for r in cases if r["set"] == "multigroup"]
    for groups in sorted({r["groups"] for r in multigroup}):
        a = next(r for r in multigroup if r["groups"] == groups and r["strategy"] == "A")
        c = next(r for r in multigroup if r["groups"] == groups and r["strategy"] == "C")
        errors_a = a["relative_l2_outside_source_region_by_group"]
        errors_c = c["relative_l2_outside_source_region_by_group"]
        table.append((0, [str(groups), seconds(a), seconds(a, a["phase_times"]["Bulk sweep"]),
                          seconds(c), seconds(c, traced(c)),
                          f"{percent(min(errors_a), 2)}--{percent(max(errors_a), 2)}",
                          f"{percent(min(errors_c), 2)}--{percent(max(errors_c), 2)}"]))
    if table:
        write("multigroup_cost.tex",
              "Groups & \\multicolumn{2}{c}{SW, 1 process (s)} & "
              "\\multicolumn{2}{c}{TH, 16 processes (s)}"
              " & \\multicolumn{2}{c}{Relative $L^2$ error over the groups (\\%)} \\\\\n"
              "\\cmidrule(lr){2-3}\\cmidrule(lr){4-5}\\cmidrule(lr){6-7}\n"
              " & solver & bulk sweep & solver & tracing and correction & SW & TH",
              "rrrrrrr", table, source)

    table = []
    for mesh, strategy in (("T3", "C"), ("T3", "U"), ("T3r", "C"), ("T3r", "U")):
        selected = [r for r in cases if r["mesh"] == mesh and r["strategy"] == strategy
                    and r["groups"] == 1 and r["set"] != "multigroup"]
        base = next((r for r in selected if r["ranks"] == r["threads"] == 1), None)
        for r in sorted(selected, key=lambda r: (r["ranks"] * r["threads"], r["threads"])):
            both = base and base["timing_rule_met"] and r["timing_rule_met"]
            speedup = base["solver_seconds"] / r["solver_seconds"] if both else None
            cores = r["ranks"] * r["threads"]
            table.append((mesh + strategy, [
                mesh, VARIANT[strategy], integer(r["num_cells"]), str(r["ranks"]),
                str(r["threads"]), seconds(r), seconds(r, traced(r)),
                "--" if speedup is None else f"{speedup:.1f}",
                "--" if speedup is None else f"{100 * speedup / cores:.0f}\\%",
                f"{r['peak_memory_gb']:.1f}"]))
    if table:
        write("scaling.tex",
              "Mesh & Variant & Cells & Processes & Threads & Solver (s) & "
              "Ray tracing and correction (s) & Speed-up & Efficiency & Peak memory (GB)",
              "llrrrrrrrr", table, source)


SEARCH_LABEL = {"segment": "By path", "leaf1": "By path, leaves of 1",
                "leaf16": "By path, leaves of 16", "shaft": "By cell"}
SEARCH_COUNTS = {"segment": "segment", "leaf1": "segment_leaf1", "leaf16": "segment_leaf16",
                 "shaft": "cell_shaft"}
SEARCH_PROBLEMS = [  # key in the reduced data, label, group of rows
    ("b24", "Cube, one material", 0), ("b3", "Cube, cubes of 3 cm", 0),
    ("b1", "Cube, cubes of 1 cm", 0), ("b0", "Cube, material at random", 0),
    ("chamber_h10", "Chamber, 10 cm", 1), ("chamber_h7", "Chamber, 7 cm", 1),
    ("k3_C", "Dog-leg, reflecting planes, 8 sources, TH", 2)]
SOURCE_POSITIONS = [("T3_C", "corner of the mesh"), ("T3_C_region", "inside the source region"),
                    ("T3_C_duct", "inside the duct"), ("T3_C_shield", "inside the shield")]


def search_label(search):
    if search.startswith("sd"):
        return f"By direction, $n = {search[2:]}$"
    return SEARCH_LABEL[search]


def search_tables(data, source):
    """Searches of the material hull: options, problems, ranks and threads, direction table."""
    cases = json.load(open(os.path.join(data, "cases.json")))
    counts_folder = data.replace("search_", "search_counts_")
    counts = {}
    for path in sorted(os.listdir(counts_folder)):
        if path.startswith("counts_"):
            for row in read_csv(os.path.join(counts_folder, path)):
                counts[(row["problem"], row["config"], row["ranks"], row["threads"])] = row
    both = f"{source} and {os.path.relpath(counts_folder, REPO)}"

    def find(problem, search, ranks=1, threads=1):
        return next((r for r in cases if r["problem"] == problem and r["search"] == search
                     and r["ranks"] == ranks and r["threads"] == threads), None)

    def ratio(base, record, value=lambda r: r["solver_seconds"]):
        if not (base and record and base["timing_rule_met"] and record["timing_rule_met"]):
            return "--"
        return f"{value(base) / value(record):.2f}"

    def per_path(problem, config, name, ranks=1):
        row = counts.get((problem, config, str(ranks), "1"))
        return "--" if row is None else f"{float(row[name]) / float(row['Paths']):.1f}"

    # Every option on one mesh and one rank.
    table = []
    base = find("T3_C", "segment")
    for group, search in enumerate(["segment", "leaf1", "leaf16", "sd64", "sd128",
                                    "sd256", "sd512"]):
        r = find("T3_C", search)
        config = SEARCH_COUNTS.get(search, "source_directions_" + search[2:])
        table.append((min(group, 3), [
            search_label(search), per_path("corner_xfine", config, "Box tests"),
            per_path("corner_xfine", config, "Triangle tests"),
            seconds(r, r["phase_times"]["Ray tracing"]), seconds(r),
            ratio(base, r, lambda c: c["phase_times"]["Ray tracing"]), ratio(base, r)]))
    write("search_options.tex",
          "Search & \\multicolumn{2}{c}{Tests per path} & \\multicolumn{2}{c}{Time (s)} & "
          "\\multicolumn{2}{c}{Speed-up over the search by path} \\\\\n"
          "\\cmidrule(lr){2-3}\\cmidrule(lr){4-5}\\cmidrule(lr){6-7}\n"
          " & bounds & triangles & ray tracing & solver & ray tracing & solver",
          "lrrrrrr", table, both)

    # The meshes of the dog-leg and the position of the source.
    table = []
    for mesh in ("T1", "T1r", "T1rr", "T2", "T3", "T3r", "P"):
        for ranks in (1, 16):
            base, r = find(f"{mesh}_C", "segment", ranks), find(f"{mesh}_C", "sd128", ranks)
            if base is None or r is None:
                continue
            table.append((0, [f"{mesh}, source at the corner", integer(base["traced_cells"]),
                              integer(base["hull_triangles"]), str(ranks),
                              seconds(base), seconds(r), ratio(base, r),
                              ratio(base, r, traced)]))
    for problem, label in SOURCE_POSITIONS[1:]:
        base, r = find(problem, "segment"), find(problem, "sd128")
        table.append((1, [f"T3, source {label}", integer(base["traced_cells"]),
                          integer(base["hull_triangles"]), "1", seconds(base), seconds(r),
                          ratio(base, r), ratio(base, r, traced)]))
    write("search_dogleg.tex",
          "Mesh and source & Cells & Hull triangles & Processes & "
          "\\multicolumn{2}{c}{Solver (s)} & \\multicolumn{2}{c}{Speed-up} \\\\\n"
          "\\cmidrule(lr){5-6}\\cmidrule(lr){7-8}\n"
          " & & & & by path & by direction & solver & tracing and correction",
          "lrrrrrrr", table, source)

    # The other problems, 64, 128 and 256 bins, with the peak memory.
    table = []
    for key, label, group in SEARCH_PROBLEMS:
        problem = key if "_" in key else f"blocks_{key}"
        for ranks, threads in sorted({(r["ranks"], r["threads"]) for r in cases
                                      if r["problem"] == problem}):
            base = find(problem, "segment", ranks, threads)
            binned = [find(problem, s, ranks, threads) for s in ("sd64", "sd128", "sd256")]
            table.append((group, [
                label, integer(base["hull_triangles"]), str(ranks), str(threads), seconds(base),
                *[seconds(r) if r else "--" for r in binned],
                *[ratio(base, r) for r in binned], f"{base['peak_memory_gb']:.1f}",
                *[f"{r['peak_memory_gb']:.1f}" if r else "--" for r in binned]]))
    write("search_problems.tex",
          "Problem & Hull triangles & Processes & Threads & \\multicolumn{4}{c}{Solver (s)} & "
          "\\multicolumn{3}{c}{Speed-up over the search by path} & "
          "\\multicolumn{4}{c}{Peak memory (GB)} \\\\\n"
          "\\cmidrule(lr){5-8}\\cmidrule(lr){9-11}\\cmidrule(lr){12-15}\n"
          " & & & & by path & $n=64$ & $n=128$ & $n=256$ & $n=64$ & $n=128$ & "
          "$n=256$ & by path & $n=64$ & $n=128$ & $n=256$",
          "lrrrrrrrrrrrrrr", table, source)

    # Ranks and threads.
    table = []
    selected = [r for r in cases if r["problem"] == "T3_C" and r["search"] == "segment"]
    for base in sorted(selected, key=lambda r: (r["threads"] > 1, r["ranks"] > 1 < r["threads"],
                                                r["ranks"] * r["threads"])):
        r = find("T3_C", "sd128", base["ranks"], base["threads"])
        if r is None:
            continue
        group = 0 if base["threads"] == 1 else 1 if base["ranks"] == 1 else 2
        table.append((group, [str(base["ranks"]), str(base["threads"]), seconds(base),
                              seconds(r), ratio(base, r), seconds(base, traced(base)),
                              seconds(r, traced(r)), ratio(base, r, traced),
                              f"{base['peak_memory_gb']:.1f}", f"{r['peak_memory_gb']:.1f}"]))
    write("search_scaling.tex",
          "Processes & Threads & \\multicolumn{3}{c}{Solver (s)} & "
          "\\multicolumn{3}{c}{Ray tracing and correction (s)} & "
          "\\multicolumn{2}{c}{Peak memory (GB)} \\\\\n"
          "\\cmidrule(lr){3-5}\\cmidrule(lr){6-8}\\cmidrule(lr){9-10}\n"
          " & & by path & by direction & ratio & by path & by direction & ratio & "
          "by path & by direction",
          "rrrrrrrrrr", table, source)

    # The direction table: work of the search and number of entries against the bins.
    table = []
    for group, (problem, label) in enumerate([
            ("blocks_b24", "Cube, one material"), ("blocks_b3", "Cube, cubes of 3 cm"),
            ("blocks_b1", "Cube, cubes of 1 cm"), ("blocks_b0", "Cube, material at random"),
            ("chamber_h10", "Chamber, 10 cm")]):
        for bins in (None, 64, 128, 256, 1024):
            config = "segment" if bins is None else f"source_directions_{bins}"
            row = counts.get((problem, config, "16", "1"))
            if row is None:
                continue
            table.append((group, [
                label if bins is None else "", "by path" if bins is None else str(bins),
                per_path(problem, config, "Box tests", 16),
                per_path(problem, config, "Triangle tests", 16),
                # A table that would need more than 2 GiB is not built (no candidate set): the
                # source uses the search by path.
                "--" if bins is None or row["Candidate sets"] == "0"
                else sci(row["Candidate triangles"])]))
    write("search_direction_table.tex",
          "Problem, 16 processes & $n$ & Bound tests per path & Triangle tests per path & "
          "Entries of the tables",
          "lrrrr", table, os.path.relpath(counts_folder, REPO))


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--commit", required=True, help="first nine characters of the OpenSn "
                        "commit in the names of the folders of data/")
    parser.add_argument("--search-commit", help="the commit of the search data "
                        "(default: --commit)")
    parser.add_argument("--cube-commit",
                        help="the commit of the cube data (default: --commit)")
    parser.add_argument("--out", help="folder that receives the files (default: tables/)")
    args = parser.parse_args()
    args.search_commit = args.search_commit or args.commit
    args.cube_commit = args.cube_commit or args.commit
    if args.out:
        global TABLES
        TABLES = os.path.abspath(args.out)
    os.makedirs(TABLES, exist_ok=True)
    data = os.path.join(REPO, "data", f"search_{args.search_commit}")
    if os.path.exists(os.path.join(data, "meta.json")):
        search_tables(data, os.path.relpath(data, REPO))
    for name, make in (("cube", cube_tables), ("dogleg", dog_leg_tables),
                       ("dogleg", cost_tables), ("blocks", blocks_tables),
                       ("kobayashi3", kobayashi3_tables), ("chamber", chamber_tables)):
        commit = args.cube_commit if name == "cube" else args.commit
        data = os.path.join(REPO, "data", f"{name}_{commit}")
        if os.path.exists(os.path.join(data, "meta.json")):
            make(data, os.path.relpath(data, REPO))
        else:
            print(f"skipped the {name} tables: no data in {os.path.relpath(data, REPO)}")


if __name__ == "__main__":
    main()
