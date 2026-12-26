"""Follow-up of Section 6 (2026-12-19): results of Trace-Hull without the conservation
correction (U) recovered from files of the campaign of 49d968252, without new runs.

Usage: python3 section6_recover.py STEP ...   (steps: convergence lineouts chamber_lines
                                               error_map)

Reads data/{dogleg,chamber}_49d968252/ of this repository and, for what the reduction did not
write, the raw runs of the campaign (read only):
~/repo/hull-upstream-gates/paper_runs/paper_update_49d968252_oneapi/. Writes
data/section6_followup_49d968252/.

  convergence    dogleg_convergence_U.csv (the rows of convergence.csv for U) and
                 chamber_convergence_U.csv (the errors behind the figure chamber_convergence,
                 for C and U), from the cases.json of the two data folders. The rows of C
                 computed here are compared with convergence.csv as a check of the routine.
  lineouts       dogleg_lineout_<mesh>.csv: the centerline samples of lineout_<mesh>.csv with
                 the column phi_U, read from <case>_lineout.csv of the U run on 16 processes
                 (written by OpenSn in that run).
  chamber_lines  chamber_lines_h10p2.csv: the samples of lines_h10p2.csv with the column
                 phi_U, evaluated on the cells of the flux file of chamber_h10p2_U_np16_nt1 as
                 reduce_campaign.chamber_accuracy does for the other variants. Signed values.
  error_map      vtk/dogleg_T3_U.vtk (vtk/ is not tracked): the cells of the flux file of
                 dogleg_T3_U_np1_nt1 with the relative L2 error of each cell, as
                 scripts/export_vtk.py writes for A and C. The picture is then rendered with
                 VISIT_FIGURES=dogleg_U visit -cli -nowin -s scripts/visit_figures.py. Also
                 writes dogleg_error_map_T3.csv: the error of the cells of A, C and U.
"""

import csv
import json
import math
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
REPO = os.path.dirname(os.path.dirname(HERE))
RAW = os.path.expanduser("~/repo/hull-upstream-gates/paper_runs/paper_update_49d968252_oneapi")
OUT = os.path.join(REPO, "data", "section6_followup_49d968252")
DOG_LEG_FAMILIES = {"T1": ["T1", "T1r", "T1rr"], "T2": ["T2", "T3", "T3r"], "K": ["K1", "K2"]}
DOG_LEG_SET = {"T1": "dogleg", "T2": "dogleg", "T3": "dogleg", "P": "dogleg", "T1r": "nested",
               "T1rr": "nested", "T3r": "nested", "K1": "nested", "K2": "nested"}
CHAMBER_FAMILIES = {"uniform": ["h10", "h7", "h5"],
                    "h10_beam_edges": ["h10", "h10p5", "h10p3", "h10p2"],
                    "h5_beam_edges": ["h5", "h5p2"]}


def write_csv(name, header, rows):
    os.makedirs(OUT, exist_ok=True)
    path = os.path.join(OUT, name)
    with open(path, "w", newline="") as file:
        writer = csv.writer(file, lineterminator="\n")
        writer.writerow(header)
        writer.writerows(rows)
    print("wrote", os.path.relpath(path, REPO), len(rows), "rows")


def convergence():
    cases = json.load(open(os.path.join(REPO, "data/dogleg_49d968252/cases.json")))

    def first(mesh, strategy):
        return next((r for r in cases if r.get("mesh") == mesh and r["strategy"] == strategy
                     and r["set"] in ("dogleg", "nested") and "relative_l2" in r), None)

    def rows_of(strategy):
        rows = []
        for family, sequence in DOG_LEG_FAMILIES.items():
            for region in ("outside_source_region", "duct", "shield"):
                previous = None
                for mesh in sequence:
                    r = first(mesh, strategy)
                    if r is None:
                        continue
                    error = r["relative_l2"][region]
                    order = ""
                    if previous:
                        ratio = (r["num_cells"] / previous[0]) ** (1.0 / 3.0)
                        order = f"{math.log(previous[1] / error) / math.log(ratio):.3f}"
                    nested = "" if not previous else ("no" if family == "K" else "yes")
                    rows.append([family, mesh, str(r["num_cells"]), f"{r['mean_edge']:.4f}",
                                 strategy, region, f"{error:.6e}", order, nested])
                    previous = (r["num_cells"], error)
        return rows

    stored = list(csv.reader(open(os.path.join(REPO, "data/dogleg_49d968252/convergence.csv"))))
    header = stored[0]
    stored_c = [row for row in stored[1:] if row[4] == "C"]
    if rows_of("C") != stored_c:
        raise SystemExit("the rows of C computed here differ from convergence.csv")
    print("check: the rows of C computed here are those of convergence.csv")
    rows = rows_of("U")
    for mesh in ("P",):  # not in a refinement sequence
        r = first(mesh, "U")
        for region in ("outside_source_region", "duct", "shield"):
            rows.append(["", mesh, str(r["num_cells"]), "", "U", region,
                         f"{r['relative_l2'][region]:.6e}", "", ""])
    write_csv("dogleg_convergence_U.csv", header, rows)

    cases = json.load(open(os.path.join(REPO, "data/chamber_49d968252/cases.json")))
    rows = []
    for family, sequence in CHAMBER_FAMILIES.items():
        for strategy in "CU":
            for mesh in sequence:
                found = [r for r in cases if r["mesh"] == mesh and r["strategy"] == strategy]
                if not found:
                    continue
                values = {(r["regions"]["air"]["relative_l2"],
                           r["regions"]["air_not_cut"]["relative_l2"]) for r in found}
                if len(values) != 1:
                    raise SystemExit(f"chamber {mesh} {strategy}: the cases differ")
                r = found[0]
                regions = r["regions"]
                rows.append([family, mesh, r["cells"], strategy,
                             " ".join(sorted(str(x["ranks"]) for x in found))]
                            + [f"{regions[name]['relative_l2']:.6e}"
                               for name in ("air", "air_not_cut", "shield", "wall", "all")]
                            + [regions["all"]["negative_nodes"]])
    write_csv("chamber_convergence_U.csv",
              ["family", "mesh", "cells", "strategy", "ranks_of_the_cases", "relative_l2_air",
               "relative_l2_air_not_cut", "relative_l2_shield", "relative_l2_wall",
               "relative_l2_all", "negative_nodes"], rows)


def lineouts():
    for mesh, set_name in DOG_LEG_SET.items():
        stored = list(csv.reader(open(
            os.path.join(REPO, f"data/dogleg_49d968252/lineout_{mesh}.csv"))))
        case = f"dogleg_{mesh}_U_np16_nt1"
        raw = list(csv.reader(open(os.path.join(RAW, set_name, case + "_lineout.csv"))))
        if len(raw) != len(stored):
            raise SystemExit(f"{mesh}: {len(raw)} samples against {len(stored)}")
        rows = []
        for a, b in zip(stored[1:], raw[1:]):
            if any(abs(float(x) - float(y)) > 1.0e-9 for x, y in zip(a[:4], b[:4])):
                raise SystemExit(f"{mesh}: the samples are not at the same points")
            rows.append(a + [f"{float(b[4]):.10e}"])
        write_csv(f"dogleg_lineout_{mesh}.csv", stored[0] + ["phi_U"], rows)
        negative = sum(float(r[-1]) < 0.0 for r in rows)
        print(f"  {mesh}: phi_U from {set_name}/{case}_lineout.csv, {negative} negative values")


def chamber_lines():
    import numpy as np
    sys.path.insert(0, os.path.join(REPO, "scripts"))
    import campaign_io as io
    import pwl
    import target_chamber as tc
    case = "chamber_h10p2_U_np16_nt1"
    _, nodes, phi, _, _ = io.read_flux(os.path.join(RAW, "chamber", case + ".h5"))
    phi = phi[:, :, 0]
    stored = list(csv.reader(open(os.path.join(REPO, "data/chamber_49d968252/lines_h10p2.csv"))))
    rows, k = [], 1
    for name, (abscissa, points) in tc.line_points().items():
        values = pwl.evaluate(nodes, phi, points)
        exact = tc.exact_flux(points)
        for n in range(len(points)):
            row = stored[k]
            k += 1
            if row[0] != name \
                    or abs(float(row[1]) - abscissa[n]) > 1.0e-5 * max(1.0, abs(abscissa[n])) \
                    or abs(float(row[5]) / exact[n] - 1.0) > 1.0e-9:
                raise SystemExit(f"{name} sample {n}: not the sample of lines_h10p2.csv")
            rows.append(row + [f"{values[n]:.10e}"])
        print(f"  {name}: {len(points)} samples, "
              f"{int((values < 0).sum())} negative values of phi_U,"
              f" smallest {values.min():.4e}")
    if k != len(stored):
        raise SystemExit("lines_h10p2.csv has more samples")
    write_csv("chamber_lines_h10p2.csv", stored[0] + ["phi_U"], rows)


def error_map():
    import numpy as np
    sys.path.insert(0, os.path.join(REPO, "scripts"))
    import campaign_io as io
    import export_vtk
    import kobayashi as kb
    errors, rows = {}, []
    for strategy, folder in (("A", "dogleg"), ("C", "dogleg"), ("U", "scaling")):
        case = f"dogleg_T3_{strategy}_np1_nt1"
        ids, nodes, phi, _, _ = io.read_flux(os.path.join(RAW, folder, case + ".h5"))
        phi = phi[:, :, 0]
        error, norm, _ = io.tet_error_terms(nodes, phi, kb.exact_flux)
        errors[strategy] = (ids, np.sqrt(error / norm))
        region = kb.regions(nodes.mean(axis=1))
        value = errors[strategy][1]
        rows.append([strategy, f"{folder}/{case}.h5", len(ids), f"{value.max():.6e}",
                     f"{np.median(value):.6e}", int((value > 0.1).sum()),
                     int((value > 0.01).sum())])
        if strategy == "U":
            xyz = nodes.reshape(-1, 3)
            os.makedirs(os.path.join(REPO, "vtk"), exist_ok=True)
            export_vtk.write_vtk(
                os.path.join(REPO, "vtk", "dogleg_T3_U.vtk"), "Dog-leg, mesh T3, strategy U", xyz,
                np.arange(len(xyz)).reshape(-1, 4), 10,
                {"phi": phi.ravel(), "phi_exact": export_vtk.exact_at_nodes(xyz, kb.exact_flux)},
                {"cell_error": value, "region": region.astype(float)})
    assert all(np.array_equal(errors["C"][0], errors[s][0]) for s in "AU")
    difference = np.abs(errors["U"][1] - errors["C"][1])
    print(f"  largest |error of U - error of C| over the cells: {difference.max():.4e}")
    write_csv("dogleg_error_map_T3.csv",
              ["strategy", "flux_file", "cells", "largest_cell_error", "median_cell_error",
               "cells_above_10_percent", "cells_above_1_percent"], rows)


if __name__ == "__main__":
    steps = {"convergence": convergence, "lineouts": lineouts, "chamber_lines": chamber_lines,
             "error_map": error_map}
    for step in sys.argv[1:]:
        steps[step]()
