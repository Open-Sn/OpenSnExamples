"""Times cases of the hull paper's campaign (OpenSn 42fea7481) with a new binary on an idle machine.

Usage: python3 -I idle_timing.py --exe <opensn> --tag <name> set:case[:reps] [...]

Each case runs the stored command of its 42fea7481 record (same pinning, ranks and threads), with
the executable replaced and the input taken from ../paper_inputs. Each repetition records the
solver time and the phase table of the log, with the load average before it. One JSON line per
case is appended to ../paper_runs/<tag>/timing.jsonl, with the stored best solver time and the
phase table of the stored log.
"""

import argparse
import json
import os
import re
import shlex
import subprocess
import time

GATES = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
PAPER_RUNS = os.path.expanduser("~/repo/opensn-hull-paper/runs")
OLD_INPUTS = os.path.expanduser("~/repo/opensn-hull-paper/inputs/")
OLD_EXE = os.path.expanduser("~/repo/opensn-hull-final-campaign/build/python/opensn")
# The paper's cases with 256 direction bins were run at e4c7cccf9, with this executable; they
# are accepted when the case has no 42fea7481 record (added 2026-12-07 for the paper update).
OLDER_COMMIT = "e4c7cccf9"
OLDER_EXE = os.path.expanduser("~/repo/opensn-hull-search-campaign/build/python/opensn")
INPUTS = os.path.join(GATES, "paper_inputs") + "/"
PHASE = re.compile(r"^\[0\]\s+(?:\d\d:\d\d:\d\d\.\d\s+)?(\S.*?\S)\s+=\s+([0-9.eE+-]+)\s*$")


def record_of(set_name, case):
    records = json.load(open(os.path.join(PAPER_RUNS, set_name, "cases.json")))
    found = [r for r in records if r["name"] == case
             and r.get("opensn", {}).get("commit", "").startswith("42fea7481")]
    if not found:
        found = [r for r in records if r["name"] == case
                 and r.get("opensn", {}).get("commit", "").startswith(OLDER_COMMIT)]
    if len(found) != 1:
        raise RuntimeError(f"{set_name}:{case}: {len(found)} records at 42fea7481")
    return found[0]


PAUSE = os.path.join(GATES, "PAUSE_TIMING")


def write_status(out_root, text):
    with open(os.path.join(out_root, "status.txt"), "w") as file:
        file.write(text + "\n")


def parse(text):
    phases = {}
    in_table = False
    solver = None
    for line in text.splitlines():
        if "generation time by phase" in line:
            in_table = True
            continue
        if in_table:
            match = PHASE.match(line)
            if match:
                phases[match.group(1)] = float(match.group(2))
                continue
            in_table = False
        if line.startswith("SolverExecuteSeconds="):
            solver = float(line.split("=")[1])
    return solver, phases


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--exe", required=True)
    parser.add_argument("--tag", required=True)
    parser.add_argument("--rep-offset", type=int, default=0,
                        help="first repetition index, so that later passes do not overwrite logs")
    parser.add_argument("cases", nargs="+")
    args = parser.parse_args()
    out_root = os.path.join(GATES, "paper_runs", args.tag)
    os.makedirs(out_root, exist_ok=True)
    for item in args.cases:
        parts = item.split(":")
        set_name, case = parts[0], parts[1]
        reps = int(parts[2]) if len(parts) > 2 else 3
        record = record_of(set_name, case)
        command = (record["command"].replace(OLD_EXE, args.exe).replace(OLDER_EXE, args.exe)
                   .replace(OLD_INPUTS, INPUTS))
        if OLD_EXE in command or OLDER_EXE in command or OLD_INPUTS in command \
                or args.exe not in command:
            raise RuntimeError(f"{item}: could not rewrite the command")
        # shlex drops the quotes of --py key="value"; quote the values again as paper_gate does.
        argv = shlex.split(command)
        for i in range(1, len(argv)):
            if argv[i - 1] == "--py":
                key = argv[i].split("=", 1)[0]
                argv[i] = f"{key}={json.dumps(record['args'][key])}"
        folder = os.path.join(out_root, set_name)
        os.makedirs(folder, exist_ok=True)
        env = dict(os.environ, OPENSN_NUM_THREADS=str(record["threads"]))
        repetitions = []
        for rep in range(args.rep_offset, args.rep_offset + reps):
            # Another job on the machine (a build, a test suite) creates PAUSE_TIMING in the gates
            # folder and waits for status.txt to say "paused" before it starts. A timing run that is
            # itself that job (run under heavy.sh) sets IDLE_TIMING_NO_PAUSE.
            while os.path.exists(PAUSE) and not os.environ.get("IDLE_TIMING_NO_PAUSE"):
                write_status(out_root, "paused")
                time.sleep(20)
            write_status(out_root, f"running {item} rep {rep} since {time.strftime('%H:%M:%S')}")
            load = os.getloadavg()[0]
            start = time.time()
            result = subprocess.run(argv, cwd=folder, env=env,
                                    stdout=subprocess.PIPE, stderr=subprocess.STDOUT, text=True)
            wall = time.time() - start
            with open(os.path.join(folder, f"{case}.rep{rep}.log"), "w") as file:
                file.write(result.stdout)
            solver, phases = parse(result.stdout)
            repetitions.append(dict(rep=rep, returncode=result.returncode, load_before=load,
                                    load_after=os.getloadavg()[0],
                                    wall=round(wall, 2), solver=solver, phases=phases))
        old_log = os.path.join(PAPER_RUNS, set_name, case + ".log")
        old_phases = parse(open(old_log).read())[1] if os.path.exists(old_log) else {}
        good = [r for r in repetitions if r["returncode"] == 0 and r["solver"] is not None]
        best = min(good, key=lambda r: r["solver"]) if good else None
        entry = dict(case=item, ranks=record["ranks"], threads=record["threads"],
                     command=command, old_solver=record.get("solver_seconds"),
                     old_phases=old_phases, best=best, repetitions=repetitions)
        with open(os.path.join(out_root, "timing.jsonl"), "a") as file:
            file.write(json.dumps(entry) + "\n")
        new = best["solver"] if best else float("nan")
        print(f"{item}: old {record.get('solver_seconds')} new {new} "
              f"loads {[round(r['load_before'], 2) for r in repetitions]}", flush=True)
    write_status(out_root, "done")


if __name__ == "__main__":
    main()
