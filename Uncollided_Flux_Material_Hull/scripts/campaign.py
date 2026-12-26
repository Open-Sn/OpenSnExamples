#!/usr/bin/env python3
"""Runs the OpenSn cases of the paper and records how each run was made.

usage: campaign.py SET [SET ...] [--only REGEX] [--repeat N] [--max-busy X] [--no-wait]
                   [--first-pass] [--opensn DIR] [--exe PATH] [--list] [--redo]

The cases of each set are defined in campaign_cases.py. Every case runs in runs/<set>/ (not
tracked) and is recorded in runs/<set>/cases.json with:

    the command, the MPI ranks, the threads and the processor binding;
    the OpenSn commit of the executable's source tree (campaign_cases.OPENSN), whether that
    tree was clean, and the time at which the executable was built;
    for each repetition: the start time, the load average of the machine (1, 5 and 15 minutes)
    just before and just after the run, the processor use by other processes just before and
    during the run, the wall time of the whole process, the wall time of solver.Execute()
    printed by the input, and the SHA-256 of the content of the flux file.

Timing rule. A case marked `timing` is repeated until --repeat repetitions (3 by default)
were quiet, with at most twice as many attempts more. A repetition is quiet when other
processes used less than --max-busy processors (1 by default) both in the five seconds
before the run, for which the script waits, and on average during the run. The use by
others is the busy time of all processors (/proc/stat) minus the processor time of the run
itself. The load average is recorded too, but it is not the test: it still carries the
previous run of this script for a few minutes. The quiet repetition with the shortest solver
time is the result, and its log is kept as <case>.log; the logs of the other repetitions are
kept as <case>.rep<i>.log. --no-wait skips the wait. Cases that are not marked `timing` run
once without waiting; their times are recorded but are not to be quoted.

The flux file must be bitwise the same in all repetitions of a case, and the same as in an
earlier record of the case; the script stops if it is not. A case that is already recorded
as complete is skipped unless --redo is given.

A discrete-ordinates case has no flux file; its point values stand for it. The
discrete-ordinates solve of OpenSn is not bitwise reproducible on more than one rank, so the
point values of such a case are compared with those of its
earlier record to a relative tolerance of POINTS_TOLERANCE, and the largest difference is
recorded as points_against_earlier_record. The earlier values are kept in
<case>_points.earlier.csv.

--first-pass is for a busy machine: every case that gives a flux no other case gives runs
once, without waiting and without processor binding; its times are recorded as not quiet.
The timing rule is then applied by a second call with --redo, which also checks that the
flux has not changed.

Run this after `module load opensn/oneapi/2026.1.1`.
"""

import argparse
import csv
import datetime
import fcntl
import hashlib
import json
import os
import re
import resource
import shutil
import socket
import subprocess
import time

import h5py

import campaign_cases

HERE = os.path.dirname(os.path.abspath(__file__))
REPO = os.path.dirname(HERE)
OPENSN = campaign_cases.OPENSN
# Raw runs are large and are not tracked: HULL_RUNS names the folder that receives them.
RUNS = os.path.abspath(os.path.expanduser(os.environ.get("HULL_RUNS",
                                                         os.path.join(REPO, "runs"))))
TREE = {"path": OPENSN}  # source tree of the executable; --opensn changes it


def load_average():
    return [float(x) for x in open("/proc/loadavg").read().split()[:3]]


def content_sha256(path):
    """SHA-256 of the datasets and attributes of an HDF5 file, in the order of their names.

    The file itself cannot be hashed: HDF5 stores the time at which each object was written.
    """
    digest = hashlib.sha256()
    with h5py.File(path, "r") as file:
        for name in sorted(file.keys()):
            data = file[name][()]
            digest.update(f"{name} {data.dtype.str} {data.shape}".encode())
            digest.update(data.tobytes())
        for name in sorted(file.attrs.keys()):
            digest.update(f"{name} {file.attrs[name]!r}".encode())
    return digest.hexdigest()


def git(*args):
    return subprocess.run(["git", "-C", TREE["path"], *args], capture_output=True, text=True,
                          check=True).stdout.strip()


def binding(ranks, threads):
    """Processor binding of MPICH for a machine with 32 cores and two threads per core."""
    if ranks * threads <= 32:
        return ["-bind-to", f"core:{threads}"] if threads > 1 else ["-bind-to", "core"]
    if ranks * threads <= 64:
        return ["-bind-to", f"hwthread:{threads}"] if threads > 1 else ["-bind-to", "hwthread"]
    return ["-bind-to", "none"]


def processor_times():
    """Busy time of all processors, in seconds, and the processor time of finished children."""
    fields = [float(x) for x in open("/proc/stat").readline().split()[1:9]]
    busy = (sum(fields) - fields[3] - fields[4]) / os.sysconf("SC_CLK_TCK")  # not idle, iowait
    children = resource.getrusage(resource.RUSAGE_CHILDREN)
    return busy, children.ru_utime + children.ru_stime


def busy_processors(interval=5.0):
    """Number of processors in use, averaged over the next `interval` seconds."""
    start = processor_times()[0]
    time.sleep(interval)
    return (processor_times()[0] - start) / interval


def wait_for_quiet(max_busy):
    """Waits until fewer than max_busy processors are in use; returns the wait and the use."""
    waited = 0.0
    while True:
        busy = busy_processors()
        if busy < max_busy:
            return waited, busy
        if waited % 600.0 < 5.0:
            print(f"  waiting for a quiet machine: {busy:.1f} processors in use", flush=True)
        time.sleep(25.0)
        waited += 30.0


def command_of(case, exe, bound):
    command = ["mpiexec", "-n", str(case["ranks"]), *bound,
               exe, "-i", os.path.join(REPO, "inputs", case["input"]), "--suppress-color"]
    for key, value in case["args"].items():
        command += ["--py", f"{key}={json.dumps(value)}"]
    return command


def flux_hash(case, folder):
    """Content hash of the flux file of a case, or of its point values when it has none."""
    flux = os.path.join(folder, case["args"]["prefix"] + ".h5")
    points = os.path.join(folder, case["args"]["prefix"] + "_points.csv")
    if os.path.exists(flux):
        return content_sha256(flux)
    if os.path.exists(points):  # a discrete-ordinates case
        return hashlib.sha256(open(points, "rb").read()).hexdigest()
    return None


POINTS_TOLERANCE = 1.0e-12


def points_files(case, folder):
    """Point values of a discrete-ordinates case, and the copy of those of its earlier run."""
    points = os.path.join(folder, case["args"]["prefix"] + "_points.csv")
    return points, points[:-len(".csv")] + ".earlier.csv"


def points_difference(first, second):
    """Largest relative difference between the fluxes of two files of point values."""
    def values(path):
        return [float(row["phi"]) for row in csv.DictReader(open(path))]
    a, b = values(first), values(second)
    if len(a) != len(b):
        return float("inf")
    return max((abs(x - y) / abs(x) for x, y in zip(a, b)), default=0.0)


def close_record(record, folder, repeat):
    """Chooses the result of a case: its shortest quiet repetition, or the shortest of all."""
    quiet = [(r["solver_seconds"], i) for i, r in enumerate(record["repetitions"]) if r["quiet"]]
    candidates = quiet or [(r["solver_seconds"], i) for i, r in enumerate(record["repetitions"])]
    seconds, index = min(candidates)
    record["quiet_repetitions"] = len(quiet)
    record["best_repetition"] = index
    record["solver_seconds"] = seconds
    name = record["name"]
    os.replace(os.path.join(folder, f"{name}.rep{index}.log"),
               os.path.join(folder, f"{name}.log"))
    record["complete"] = True
    return record


# Processors of the lanes: cores of the two sockets in turn, spread over each socket.
LANE_CPUS = [0, 16, 8, 24, 4, 20, 12, 28, 2, 18, 10, 26, 6, 22, 14, 30]


def run_batch(batch, exe, repeat, max_busy, opensn):
    """Runs one-rank, one-thread cases at the same time, each pinned to its own core.

    batch is a list of (case, folder, earlier record or None). Every repetition starts all
    the cases together on a quiet machine. It is quiet when other processes used less than
    max_busy processors before it and on average until its last case ended; the processor
    time of the cases of the batch is not counted as other use. Returns the records.
    """
    records = []
    for lane, (case, folder, earlier) in enumerate(batch):
        command = ["taskset", "-c", str(LANE_CPUS[lane])] + command_of(
            case, exe, ["-bind-to", "none"])
        records.append(dict(case, command=" ".join(command), opensn=opensn,
                            host=socket.gethostname(), repetitions=[], complete=False))
    names = [case["name"] for case, _, _ in batch]
    env = dict(os.environ, OPENSN_NUM_THREADS="1")
    for index in range(3 * repeat):
        waited, busy_before = wait_for_quiet(max_busy)
        before = load_average()
        start = datetime.datetime.now().isoformat(timespec="seconds")
        clock = time.time()
        busy_start, own_start = processor_times()
        running = {}
        for lane, (record, (case, folder, _)) in enumerate(zip(records, batch)):
            log = os.path.join(folder, f"{case['name']}.rep{index}.log")
            running[lane] = (subprocess.Popen(record["command"].split(" "), cwd=folder, env=env,
                                              stdout=open(log, "w"), stderr=subprocess.STDOUT),
                             log)
        walls, codes = {}, {}
        while len(walls) < len(running):
            for lane, (process, _) in running.items():
                if lane not in walls and process.poll() is not None:
                    walls[lane], codes[lane] = time.time() - clock, process.returncode
            time.sleep(0.02)
        for process, _ in running.values():
            process.wait()
        batch_wall = time.time() - clock
        busy_end, own_end = processor_times()
        others = ((busy_end - busy_start) - (own_end - own_start)) / batch_wall
        after = load_average()
        quiet = bool(busy_before < max_busy and others < max_busy)
        for lane, (record, (case, folder, earlier)) in enumerate(zip(records, batch)):
            log = running[lane][1]
            text = open(log).read()
            match = re.search(r"SolverExecuteSeconds=([0-9.eE+-]+)", text)
            if codes[lane] != 0 or "RunDone=" not in text or not match:
                record["failed"] = f"repetition {index}: see {os.path.relpath(log, REPO)}"
                continue
            repetition = {"start": start, "waited_seconds": waited, "load_before": before,
                          "load_after": after, "busy_processors_before": busy_before,
                          "other_processors_during": others,
                          "own_processors_during": (own_end - own_start) / batch_wall,
                          "quiet": quiet, "wall_seconds": walls[lane],
                          "solver_seconds": float(match.group(1)),
                          "flux_sha256": flux_hash(case, folder),
                          "processor": LANE_CPUS[lane], "run_together_with": names}
            record["repetitions"].append(repetition)
            first = record["repetitions"][0]["flux_sha256"]
            if first != repetition["flux_sha256"]:
                record["failed"] = f"the flux file of repetition {index} differs from repetition 0"
            if earlier and earlier["repetitions"][0]["flux_sha256"] != repetition["flux_sha256"]:
                record["failed"] = "the flux file differs from the earlier record of this case"
        if any("failed" in record for record in records):
            break
        if sum(r["quiet"] for r in records[0]["repetitions"]) >= repeat:
            break
    for record, (case, folder, _) in zip(records, batch):
        if "failed" not in record:
            close_record(record, folder, repeat)
    return records


def run_case(case, folder, exe, repeat, max_busy, wait, opensn, earlier=None, bind=True):
    name = case["name"]
    bound = binding(case["ranks"], case["threads"]) if bind else ["-bind-to", "none"]
    command = command_of(case, exe, bound)
    env = dict(os.environ, OPENSN_NUM_THREADS=str(case["threads"]))
    record = dict(case, command=" ".join(command), opensn=opensn, host=socket.gethostname(),
                  repetitions=[], complete=False)
    timing = case.get("timing", False)
    attempts = 3 * repeat if (timing and wait) else (repeat if timing else 1)
    points, earlier_points = points_files(case, folder)
    has_flux_file = os.path.exists(os.path.join(folder, case["args"]["prefix"] + ".h5"))
    if earlier and os.path.exists(points) and not has_flux_file:
        shutil.copyfile(points, earlier_points)
    for index in range(attempts):
        if timing and wait:
            waited, busy_before = wait_for_quiet(max_busy)
        else:
            waited, busy_before = 0.0, busy_processors(2.0)
        before = load_average()
        start = datetime.datetime.now().isoformat(timespec="seconds")
        clock = time.time()
        busy_start, own_start = processor_times()
        result = subprocess.run(command, cwd=folder, env=env, stdout=subprocess.PIPE,
                                stderr=subprocess.STDOUT, text=True)
        wall = time.time() - clock
        busy_end, own_end = processor_times()
        others = ((busy_end - busy_start) - (own_end - own_start)) / wall
        after = load_average()
        log = os.path.join(folder, f"{name}.rep{index}.log")
        open(log, "w").write(result.stdout)
        match = re.search(r"SolverExecuteSeconds=([0-9.eE+-]+)", result.stdout)
        if result.returncode != 0 or "RunDone=" not in result.stdout or not match:
            record["failed"] = f"repetition {index}: see {os.path.relpath(log, REPO)}"
            return record
        repetition = {"start": start, "waited_seconds": waited, "load_before": before,
                      "load_after": after, "busy_processors_before": busy_before,
                      "other_processors_during": others,
                      "own_processors_during": (own_end - own_start) / wall,
                      "quiet": bool(timing and busy_before < max_busy and others < max_busy),
                      "wall_seconds": wall, "solver_seconds": float(match.group(1)),
                      "flux_sha256": flux_hash(case, folder)}
        record["repetitions"].append(repetition)
        if record["repetitions"][0]["flux_sha256"] != repetition["flux_sha256"]:
            record["failed"] = f"the flux file of repetition {index} differs from repetition 0"
            return record
        if earlier and earlier["repetitions"][0]["flux_sha256"] != repetition["flux_sha256"]:
            if not has_flux_file and os.path.exists(earlier_points):
                difference = points_difference(earlier_points, points)
                record["points_against_earlier_record"] = difference
                if difference > POINTS_TOLERANCE:
                    record["failed"] = ("the point values differ from the earlier record of "
                                        f"this case by {difference:.2e}")
                    return record
            else:
                record["failed"] = "the flux file differs from the earlier record of this case"
                return record
        quiet = [(r["solver_seconds"], i) for i, r in enumerate(record["repetitions"])
                 if r["quiet"]]
        if len(quiet) >= repeat:
            break
    return close_record(record, folder, repeat)


def save(cases_file, record):
    """Adds the record of a case to the file of its set.

    Several drivers may run different cases of one set at once: the file is read again under
    a lock before the record is added.
    """
    with open(cases_file + ".lock", "w") as lock:
        fcntl.flock(lock, fcntl.LOCK_EX)
        records = {}
        if os.path.exists(cases_file):
            records = {r["name"]: r for r in json.load(open(cases_file))}
        records[record["name"]] = record
        json.dump(list(records.values()), open(cases_file + ".tmp", "w"), indent=1)
        os.replace(cases_file + ".tmp", cases_file)


def report(set_name, record):
    if not record["complete"]:
        raise SystemExit(f"{set_name}/{record['name']} failed: {record['failed']}")
    times = ", ".join(f"{r['solver_seconds']:.2f}" for r in record["repetitions"])
    others = ", ".join(f"{r['other_processors_during']:.1f}" for r in record["repetitions"])
    print(f"    {record['name']}: solver {times} s; other processors in use during the runs: "
          f"{others}; quiet repetitions: {record['quiet_repetitions']}", flush=True)


def run_lanes(args, opensn):
    """Runs the one-rank, one-thread timing cases of the sets, args.lanes at a time."""
    pending = []
    for name in args.sets:
        folder = os.path.join(RUNS, name + args.folder_suffix)
        os.makedirs(folder, exist_ok=True)
        cases_file = os.path.join(folder, "cases.json")
        records = {}
        if os.path.exists(cases_file):
            records = {record["name"]: record for record in json.load(open(cases_file))}
        for case in campaign_cases.SETS[name]():
            if not (case.get("timing") and case["ranks"] == 1 and case["threads"] == 1):
                continue
            if args.only and not re.search(args.only, case["name"]):
                continue
            done = records.get(case["name"])
            if done and not args.redo and finished(done, case, args):
                continue
            # Cases of similar length are run together: the longest earlier run is the guide.
            length = max([r["wall_seconds"] for r in done["repetitions"]], default=0.0) \
                if done else 0.0
            earlier = done if done and done.get("complete") else None
            pending.append((length, name, case, folder, earlier, cases_file))
    pending.sort(key=lambda item: -item[0])
    if args.list:
        for length, name, case, _, _, _ in pending:
            print(name, case["name"], f"{length:.0f} s")
        return
    for first in range(0, len(pending), args.lanes):
        chunk = pending[first:first + args.lanes]
        print(f"{datetime.datetime.now():%H:%M:%S} together: "
              + ", ".join(f"{name}/{case['name']}" for _, name, case, _, _, _ in chunk),
              flush=True)
        records = run_batch([(case, folder, earlier) for _, _, case, folder, earlier, _ in chunk],
                            args.exe, args.repeat, args.max_busy, opensn)
        for record, (_, name, _, _, _, cases_file) in zip(records, chunk):
            save(cases_file, record)
        for record, (_, name, _, _, _, _) in zip(records, chunk):
            report(name, record)


def finished(done, case, args):
    """Whether the record of a case makes a new run unnecessary.

    The record must be complete and come from the same executable. For the timing of a case
    under the timing rule it must also have enough quiet repetitions; with --first-pass, any
    complete run of the executable will do, since only the flux is wanted.
    """
    if not done.get("complete") or done["opensn"]["executable"] != args.exe:
        return False
    if args.first_pass or not case.get("timing"):
        return True
    return not done.get("first_pass_only") and done.get("quiet_repetitions", 0) >= args.repeat


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("sets", nargs="+")
    parser.add_argument("--only")
    parser.add_argument("--repeat", type=int, default=3)
    parser.add_argument("--max-busy", type=float, default=1.0)
    parser.add_argument("--no-wait", action="store_true")
    parser.add_argument("--first-pass", action="store_true")
    parser.add_argument("--opensn", help="source tree of the executable, when it is not "
                        "campaign_cases.OPENSN; its commit is recorded with every case")
    parser.add_argument("--exe")
    parser.add_argument("--list", action="store_true")
    parser.add_argument("--redo", action="store_true")
    parser.add_argument("--lanes", type=int, default=0,
                        help="run only the one-rank, one-thread timing cases, this many at a "
                        "time, each pinned to its own core")
    parser.add_argument("--serial-only", action="store_true",
                        help="skip the one-rank, one-thread timing cases (see --lanes)")
    parser.add_argument("--folder-suffix", default="",
                        help="run in runs/<set><suffix>, to keep a second record of a set")
    args = parser.parse_args()
    if args.opensn:
        TREE["path"] = os.path.abspath(os.path.expanduser(args.opensn))
    args.exe = (args.exe or os.environ.get("OPENSN")
                or os.path.join(TREE["path"], "build", "python", "opensn"))

    # --list only prints the cases: it needs neither the source tree nor the executable.
    opensn = None if args.list else {
        "commit": git("rev-parse", "HEAD"),
        "branch": git("rev-parse", "--abbrev-ref", "HEAD"),
        "branches_with_commit": [
            name for name in git("branch", "--contains", "HEAD",
                                 "--format=%(refname:short)").split("\n")
            if not name.startswith("(")],
        "clean": git("status", "--porcelain", "--untracked-files=no") == "",
        "executable": args.exe,
        "executable_modified": datetime.datetime.fromtimestamp(
            os.path.getmtime(args.exe)).isoformat(timespec="seconds")}
    if args.lanes and not args.list:
        return run_lanes(args, opensn)
    for name in args.sets:
        cases = campaign_cases.SETS[name]()
        if args.serial_only:
            cases = [case for case in cases if not (
                case.get("timing") and case["ranks"] == 1 and case["threads"] == 1)]
        if args.only:
            cases = [case for case in cases if re.search(args.only, case["name"])]
        if args.first_pass:
            cases = [dict(case, timing=False) for case in cases if case["first_pass"]]
        if args.list:
            for case in cases:
                print(name, case["name"], case["ranks"], case["threads"],
                      "timing" if case.get("timing") else "")
            continue
        folder = os.path.join(RUNS, name + args.folder_suffix)
        os.makedirs(folder, exist_ok=True)
        cases_file = os.path.join(folder, "cases.json")
        records = {}
        if os.path.exists(cases_file):
            records = {record["name"]: record for record in json.load(open(cases_file))}
        for case in cases:
            done = records.get(case["name"])
            if done and not args.redo and finished(done, case, args):
                continue
            if done and not done.get("complete"):
                done = None
            print(f"{datetime.datetime.now():%H:%M:%S} {name}/{case['name']}", flush=True)
            record = run_case(case, folder, args.exe, args.repeat, args.max_busy,
                              not args.no_wait, opensn, done, not args.first_pass)
            if args.first_pass:
                record["first_pass_only"] = True
            save(cases_file, record)
            if not record["complete"]:
                raise SystemExit(f"{name}/{case['name']} failed: {record['failed']}")
            times = ", ".join(f"{r['solver_seconds']:.2f}" for r in record["repetitions"])
            others = ", ".join(f"{r['other_processors_during']:.1f}"
                               for r in record["repetitions"])
            print(f"    solver {times} s; other processors in use during the runs: {others}; "
                  f"quiet repetitions: {record['quiet_repetitions']}", flush=True)


if __name__ == "__main__":
    main()
