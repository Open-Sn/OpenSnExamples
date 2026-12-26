#!/usr/bin/env python3
"""Runs cases of the campaign on the searches of the material hull.

usage: run_search_campaign.py --problems NAME ... [--configs NAME ...] [--mode counts|times]
                              [--ranks 1] [--threads 1] [--repeat 2] [--exe PATH]

Extended from ../hull_tracer_search/run_search_study.py. A case is a problem (an input and
its arguments, see PROBLEMS) run with one configuration of the tracer (see CONFIGS) on a
number of ranks and threads.

--mode counts runs each case --repeat times with the statistics of the tracer. It records the
counts of the work, which do not depend on the machine, and the search time summed over the
ranks and threads, which does. It keeps the diagnostics file, which holds the same counts for
each cell.

--mode times runs each case --repeat times without the statistics and records the shortest
wall time of the ray-tracing phase, with the load average before each run. Run it only on a
quiet machine.

Checks, which stop the script with the command line of the case when they fail:
- the flux moments are those of "segment" on the same ranks and threads, bit for bit or to
  FLUX_TOLERANCE of the largest value (recorded in "largest difference from segment"; the
  script runs "segment" first when its files are not there);
- the counts are the same in every repeat;
- Paths, Segments and Crossings, in total and for each cell, are those of every other case of
  the problem already recorded in data/, whatever its search, ranks and threads.

Outputs: runs/search_counts_<commit>/ (logs and solver files, not tracked) and
data/search_counts_<commit>/<mode>_np<R>_nt<T>.csv, where the rows of earlier invocations
are kept. run_counts.sh runs the cases of the paper.
"""

import argparse
import csv
import glob
import hashlib
import os
import re
import shlex
import subprocess
import sys

import h5py
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
PAPER = os.path.dirname(HERE)
# Source tree of the OpenSn that runs the cases (OPENSN_SRC): its commit names the output
# folders and its test suite holds the dog-leg meshes. The results of the paper are those of
# 49d968252 (Release, Intel oneAPI 2026.2.0).
REPO = os.path.abspath(os.path.expanduser(os.environ.get("OPENSN_SRC", "~/opensn")))
COMMIT = os.popen(f"git -C {shlex.quote(REPO)} rev-parse --short=9 HEAD").read().strip() \
    or "unknown"
RUNS = os.environ.get("COUNTS_RUNS",  # logs and solver files, not tracked
                      os.path.join(os.path.abspath(os.path.expanduser(os.environ.get(
                          "HULL_RUNS", os.path.join(PAPER, "runs")))),
                          "search_counts_" + COMMIT))
DATA = os.environ.get("COUNTS_DATA", os.path.join(PAPER, "data", "search_counts_" + COMMIT))
# Largest difference of the flux moments from those of "segment", relative to the largest
# value, accepted (and recorded): since 49d968252 the searches of the reflecting problems give
# fluxes that differ in the last bits.
FLUX_TOLERANCE = 1e-12
KOBAYASHI_MESHES = os.path.join(REPO, "test", "assets", "mesh", "kobayashi")
# Meshes of the first paper's campaign (written by the scripts of its repository).
PAPER_MESHES = os.path.abspath(os.path.expanduser(os.environ.get(
    "HULL_MESHES", os.path.join(PAPER, "meshes"))))

# Name of each configuration and the options of the tracer it sets. "segment" is the
# original method and the reference of every comparison.
# Since OpenSn 5d2e05dd4 the default search depends on the method, so every configuration
# names its search.
CONFIGS = {
    "segment": {"hull_tracer_search": "segment"},
    "segment_leaf1": {"hull_tracer_search": "segment", "hull_tracer_leaf_size": 1},
    "segment_leaf16": {"hull_tracer_search": "segment", "hull_tracer_leaf_size": 16},
    "cell_shaft": {"hull_tracer_search": "cell_shaft"},
}
for bins in (16, 32, 64, 128, 256, 512, 1024):
    CONFIGS[f"source_directions_{bins}"] = {"hull_tracer_search": "source_directions",
                                            "hull_tracer_direction_bins": bins}


def dog_leg(mesh, strategy="C", **arguments):
    return ("dog_leg.py", dict(mesh_name=mesh, mesh_dir=KOBAYASHI_MESHES, strategy=strategy,
                               **arguments))


def at(x, y, z):
    return {"source_x": x, "source_y": y, "source_z": z}


# Name of each problem, its input in inputs/ and the arguments of the input.
PROBLEMS = {}
for mesh in ("coarse", "fine", "xfine", "polyhedra"):
    # The source at the corner of the mesh, on three boundary planes.
    PROBLEMS[f"corner_{mesh}"] = dog_leg(mesh)
    PROBLEMS[f"corner_{mesh}_B"] = dog_leg(mesh, "B")
    # The source strictly inside a cell: in the source region, in the first leg of the duct
    # and in the shield, away from every boundary plane.
    PROBLEMS[f"inside_source_region_{mesh}"] = dog_leg(mesh, **at(4.3, 5.7, 3.1))
    PROBLEMS[f"inside_duct_{mesh}"] = dog_leg(mesh, **at(5.3, 31.7, 4.1))
    PROBLEMS[f"inside_shield_{mesh}"] = dog_leg(mesh, **at(33.3, 71.7, 14.1))
    # Eight sources, without and with reflecting planes (image sources).
    PROBLEMS[f"gauss8_{mesh}"] = dog_leg(mesh, sources="gauss8")
    PROBLEMS[f"gauss8_{mesh}_B"] = dog_leg(mesh, "B", sources="gauss8")
    PROBLEMS[f"gauss8_reflecting_{mesh}"] = dog_leg(mesh, sources="gauss8", reflecting=True)
# Problems of the first paper with a large hull: a cube of two materials alternating as a
# checkerboard of cubes of side b, or at random per cell (b = 0), and a target chamber.
for b in (24, 3, 1, 0):
    PROBLEMS[f"blocks_b{b}"] = ("material_blocks.py", dict(
        mesh_file=os.path.join(PAPER_MESHES, f"blocks_n24_b{b}.msh"), strategy="C"))
for h in (10, 7, "10p5", "10p3"):
    PROBLEMS[f"chamber_h{h}"] = ("target_chamber.py", dict(
        mesh_file=os.path.join(PAPER_MESHES, f"target_chamber_h{h}.msh"), strategy="C"))

COUNTS = ["Paths", "Segments", "Box tests", "Triangle tests", "Crossings", "Candidate sets",
          "Candidate box tests", "Candidate triangles"]
INVARIANT = ["Paths", "Segments", "Crossings"]
TIMES = ["Search time (s)", "Collection time (s)"]
PHASES = ["Material hull", "Ray tracing", "Conservation correction", "Bulk sweep",
          "Image sources"]


def value_of(log, label):
    """Value printed after 'label =' in the log of the solver, or None."""
    # The upstream log prints the elapsed time after the rank.
    match = re.search(r"^\[0\]\s+(?:\d+:\d\d:\d\d\.\d\s+)?" + re.escape(label) + r"\s+= (\S+)",
                      log, re.MULTILINE)
    return None if match is None else match.group(1)


def datasets(file_name):
    """Datasets and attributes of an HDF5 file as bytes."""
    items = {}
    with h5py.File(file_name, "r") as file:
        file.visititems(lambda name, obj: items.update({name: np.asarray(obj[()]).tobytes()})
                        if isinstance(obj, h5py.Dataset) else None)
        for name, value in file.attrs.items():
            items["@" + name] = np.asarray(value).tobytes()
    return items


def flux_difference(file_name, reference_name):
    """Largest difference of the datasets of two solver files, relative to the
    largest absolute value of the reference dataset; None if their names or shapes differ."""
    largest = 0.0
    with h5py.File(file_name, "r") as a, h5py.File(reference_name, "r") as b:
        names = []
        a.visititems(lambda n, o: names.append(n) if isinstance(o, h5py.Dataset) else None)
        other = []
        b.visititems(lambda n, o: other.append(n) if isinstance(o, h5py.Dataset) else None)
        if sorted(names) != sorted(other):
            return None
        for name in names:
            x, y = np.asarray(a[name][()]), np.asarray(b[name][()])
            if x.shape != y.shape:
                return None
            if x.tobytes() == y.tobytes():
                continue
            if not np.issubdtype(x.dtype, np.floating):
                return None
            scale = float(np.max(np.abs(y))) or 1.0
            largest = max(largest, float(np.max(np.abs(x - y))) / scale)
    return largest


def cell_invariants(file_name):
    """SHA-256 of the cell ids and of Paths, Segments and Crossings of each cell."""
    digest = hashlib.sha256()
    with h5py.File(file_name, "r") as file:
        for name in ["hull tracer cell ids"] + ["hull tracer cell " + n.lower() for n in INVARIANT]:
            digest.update(np.asarray(file[name][()]).astype(np.int64).tobytes())
    return digest.hexdigest()


def command_of(args, problem, config, statistics, prefix):
    input_name, arguments = PROBLEMS[problem]
    options = dict(arguments, prefix=prefix, **CONFIGS[config], hull_tracer_statistics=statistics)
    # --mode counts runs unbound, so that several invocations can run at the same time.
    binding = "none" if args.mode == "counts" else f"core:{args.threads}"
    command = ["mpiexec", "-n", str(args.ranks), "-bind-to", binding, args.exe,
               "-i", os.path.join(HERE, "inputs", input_name), "--suppress-color"]
    for name, value in options.items():
        command += ["--py", f"{name}={value!r}".replace("'", '"')]
    return command


def run(args, problem, config, statistics, prefix):
    """Runs one case and returns its log."""
    command = command_of(args, problem, config, statistics, prefix)
    env = dict(os.environ, OPENSN_NUM_THREADS=str(args.threads))
    result = subprocess.run(command, cwd=RUNS, env=env,
                            stdout=subprocess.PIPE, stderr=subprocess.STDOUT, text=True)
    with open(os.path.join(RUNS, prefix + ".log"), "w") as file:
        file.write(result.stdout)
    if result.returncode != 0 or "SearchCaseDone" not in result.stdout:
        raise RuntimeError(f"{prefix} failed; see runs/{prefix}.log\n  "
                           + f"OPENSN_NUM_THREADS={args.threads} " + shlex.join(command))
    return result.stdout


def failure(args, problem, config, statistics, prefix, message):
    return RuntimeError(f"{prefix}: {message}\n  OPENSN_NUM_THREADS={args.threads} "
                        + shlex.join(command_of(args, problem, config, statistics, prefix)))


def recorded_invariants(problem):
    """Invariant counts of the cases of a problem recorded by earlier invocations."""
    found = {}
    for path in glob.glob(os.path.join(DATA, "counts_np*_nt*.csv")):
        for row in csv.DictReader(open(path)):
            if row["problem"] == problem:
                key = f"{row['config']} on {row['ranks']} ranks and {row['threads']} threads"
                found[key] = tuple(row[name] for name in INVARIANT) + (row["cell invariants"],)
    return found


def counts_case(args, problem, config, tag):
    prefix = f"{problem}_{config}_{tag}"
    counts, best = None, None
    for _ in range(args.repeat):
        log = run(args, problem, config, True, prefix)
        found = {name: int(value_of(log, name)) for name in COUNTS}
        found["cell invariants"] = cell_invariants(os.path.join(RUNS, prefix + "_diagnostics.h5"))
        if counts is not None and found != counts:
            raise failure(args, problem, config, True, prefix,
                          "the counts changed between repeats")
        counts = found
        times = {name: float(value_of(log, name)) for name in TIMES}
        if best is None or times["Search time (s)"] < best["Search time (s)"]:
            best = dict(times, **{"Ray tracing with statistics (s)":
                                  float(value_of(log, "Ray tracing"))})
    mine = tuple(str(counts[name]) for name in INVARIANT) + (counts["cell invariants"],)
    for other, theirs in recorded_invariants(problem).items():
        if theirs != mine:
            raise failure(args, problem, config, True, prefix,
                          f"Paths, Segments or Crossings differ from those of {other}")
    return dict(counts, **best), prefix


def times_case(args, problem, config, tag):
    prefix = f"{problem}_{config}_{tag}_t"
    best, loads = None, []
    for _ in range(args.repeat):
        loads.append(os.getloadavg()[0])
        log = run(args, problem, config, False, prefix)
        phases = {phase + " (s)": float(value_of(log, phase)) for phase in PHASES}
        if best is None or phases["Ray tracing (s)"] < best["Ray tracing (s)"]:
            best = phases
    return dict(best, **{"load averages before": " ".join(f"{x:.2f}" for x in loads)}), prefix


def main():
    parser = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    parser.add_argument("--exe", default=os.environ.get("OPENSN") or os.path.join(
        REPO, "build", "python", "opensn"))
    parser.add_argument("--problems", nargs="+", required=True, choices=sorted(PROBLEMS))
    parser.add_argument("--configs", nargs="+", default=["segment", "source_directions_256"],
                        choices=sorted(CONFIGS))
    parser.add_argument("--mode", choices=["counts", "times"], default="counts")
    parser.add_argument("--ranks", type=int, default=1)
    parser.add_argument("--threads", type=int, default=1)
    parser.add_argument("--repeat", type=int, default=2)
    args = parser.parse_args()
    os.makedirs(RUNS, exist_ok=True)
    os.makedirs(DATA, exist_ok=True)
    tag = f"np{args.ranks}_nt{args.threads}"
    path = os.path.join(DATA, f"{args.mode}_{tag}.csv")
    rows = {}
    if os.path.exists(path):
        rows = {(row["problem"], row["config"]): row for row in csv.DictReader(open(path))}
    case = counts_case if args.mode == "counts" else times_case

    for problem in args.problems:
        configs = ["segment"] + [c for c in args.configs if c != "segment"]
        reference = None
        for config in configs:
            suffix = "" if args.mode == "counts" else "_t"
            flux_file = os.path.join(RUNS, f"{problem}_{config}_{tag}{suffix}.h5")
            if config == "segment" and "segment" not in args.configs and os.path.exists(flux_file):
                reference = datasets(flux_file)  # the reference of an earlier invocation
                continue
            values, prefix = case(args, problem, config, tag)
            flux = datasets(flux_file)
            reference = flux if config == "segment" else reference
            difference = 0.0
            if flux != reference:
                # A round-off difference is accepted, and recorded.
                segment_file = os.path.join(RUNS, f"{problem}_segment_{tag}{suffix}.h5")
                difference = flux_difference(flux_file, segment_file)
                if difference is None or difference > FLUX_TOLERANCE:
                    raise failure(args, problem, config, args.mode == "counts", prefix,
                                  'the flux moments differ from those of "segment" by '
                                  f"{difference}")
            row = {"problem": problem, "config": config, "ranks": args.ranks,
                   "threads": args.threads, **values, "identical to segment": flux == reference,
                   "largest difference from segment": f"{difference:.3g}"}
            rows[(problem, config)] = row
            print(", ".join(f"{name}={value}" for name, value in row.items()))
            sys.stdout.flush()
            with open(path, "w", newline="") as file:
                writer = csv.DictWriter(file, fieldnames=list(row))
                writer.writeheader()
                writer.writerows(rows.values())


if __name__ == "__main__":
    main()
