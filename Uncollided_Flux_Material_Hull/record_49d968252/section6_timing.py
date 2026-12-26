"""Follow-up timing of Section 6 (2026-12-19): cases the campaign of 49d968252 did not run.

Usage: python3 -I section6_timing.py [--dry-run] [--rep-offset K] GROUP_OR_CASE[:reps] ...
       GROUP is essential, next, optional, control or tw; a case is one name of CASES.

Each case runs the stored command of a template case of the paper's campaign
(runs/<set>/cases.json), as idle_timing.py does (executable of 49d968252, inputs of
~/repo/hull-upstream-gates/paper_inputs, one thread per process), with the prefix, the
strategy and, where the table below says so, the number of processes and the pinning
replaced. U is Trace-Hull without the conservation correction, C with it, W is Trace-Walk.

Unlike idle_timing.py this script writes inside this repository, in
runs/section6_49d968252/<set>/ (not tracked), and it checks before every repetition that the
machine is idle: the processors busy over a 5 s sample must be below IDLE_LIMIT, else it
waits. It records that number, the processors used by the run and by everything else during
the run, and appends one JSON line per case to runs/section6_49d968252/timing.jsonl.
"""

import argparse
import json
import os
import re
import resource
import shlex
import subprocess
import time

REPO = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
PAPER_RUNS = os.path.join(REPO, "runs")
OUT_ROOT = os.path.join(PAPER_RUNS, "section6_49d968252")
UNFOLD = os.path.expanduser("~/repo/opensn-hull-unfold")
EXE = os.path.join(UNFOLD, "build-oneapi/python/opensn")
COMMIT = "49d968252"
OLD_EXE = os.path.expanduser("~/repo/opensn-hull-final-campaign/build/python/opensn")
OLD_INPUTS = os.path.expanduser("~/repo/opensn-hull-paper/inputs/")
INPUTS = os.path.expanduser("~/repo/hull-upstream-gates/paper_inputs/")
MODULE = "source /etc/profile.d/modules.sh; module purge; module load opensn/oneapi/2026.2.0; "
IDLE_LIMIT = 0.5      # busy processors before a repetition
IDLE_WAIT = 3600      # seconds to wait for the machine to become idle before giving up
PHASE = re.compile(r"^\[0\]\s+(?:\d\d:\d\d:\d\d\.\d\s+)?(\S.*?\S)\s+=\s+([0-9.eE+-]+)\s*$")

# Pinning of the campaign: one process is pinned with taskset and not bound by MPI; several
# processes are bound to cores by MPI.
PIN_ONE = "taskset -c 0 mpiexec -n 1 -bind-to none"


def pin_many(n):
    return f"mpiexec -n {n} -bind-to core"


# name: (group, output set, template set, template case, launch prefix or None to keep the
# template's). A template of the same mesh and number of processes keeps its launch prefix.
CASES = {}


def add(group, name, out_set, template_set, template, launch=None):
    CASES[name] = (group, out_set, template_set, template, launch)


add("essential", "dogleg_T3r_U_np1_nt1", "scaling_large", "scaling_large", "dogleg_T3r_C_np1_nt1")
add("essential", "chamber_h5p2_U_np1_nt1", "chamber", "chamber", "chamber_h5p2_C_np1_nt1")
add("essential", "chamber_h5p2_U_np16_nt1", "chamber", "chamber", "chamber_h5p2_C_np16_nt1")
add("essential", "dogleg_P_U_np1_nt1", "dogleg", "dogleg", "dogleg_P_C_np1_nt1")
for mesh in ("T1", "T2"):
    add("next", f"dogleg_{mesh}_U_np1_nt1", "dogleg", "dogleg", f"dogleg_{mesh}_C_np1_nt1")
# The chamber meshes h10, h5 and h10p2 have no Trace-Hull case on one process: the template is
# the case on 16 processes, launched as the one-process cases of the sweep on these meshes.
for mesh in ("h10", "h5", "h10p2"):
    for variant in ("U", "C"):
        add("next", f"chamber_{mesh}_{variant}_np1_nt1", "chamber", "chamber",
            f"chamber_{mesh}_C_np16_nt1", PIN_ONE)
add("next", "dogleg_T3_U_np2_nt1", "scaling", "scaling", "dogleg_T3_C_np2_nt1")
add("next", "dogleg_T3_U_np4_nt1", "scaling", "dogleg", "dogleg_T3_C_np4_nt1")
add("next", "dogleg_T3_U_np8_nt1", "scaling", "scaling", "dogleg_T3_C_np8_nt1")
for mesh in ("T1", "T2", "P"):
    for variant in ("U", "C"):
        add("optional", f"dogleg_{mesh}_{variant}_np32_nt1", "dogleg", "dogleg",
            f"dogleg_{mesh}_C_np16_nt1", pin_many(32))
for mesh in ("h10", "h5", "h10p2"):
    for variant in ("U", "C"):
        add("optional", f"chamber_{mesh}_{variant}_np32_nt1", "chamber", "chamber",
            f"chamber_{mesh}_C_np16_nt1", pin_many(32))

# Controls: cases of the campaign of 2026-12-06/07, run again unchanged (stored command, same
# name) to compare the times of this series with those of the campaign.
for control_set, control in (("dogleg", "dogleg_T3_C_np1_nt1"),
                             ("scaling_large", "dogleg_T3r_C_np1_nt1"),
                             ("scaling", "dogleg_T3_C_np32_nt1"),
                             ("chamber", "chamber_h7_C_np1_nt1"),
                             ("chamber", "chamber_h5p2_C_np16_nt1")):
    add("control", control, control_set, control_set, control)

# Trace-Walk (W, the cell walk), one process, added on 2026-12-19: ONE run each (ask for
# "tw:1" or a case with ":1"), not three repetitions. The template is the Trace-Hull case of
# the same mesh; where it runs on 16 processes the launch is that of the one-process cases.
add("tw", "dogleg_T3r_W_np1_nt1", "scaling_large", "scaling_large", "dogleg_T3r_C_np1_nt1")
add("tw", "chamber_h7_W_np1_nt1", "chamber_walk", "chamber", "chamber_h7_C_np1_nt1")
add("tw", "chamber_h5_W_np1_nt1", "chamber_walk", "chamber", "chamber_h5_C_np16_nt1", PIN_ONE)
add("tw", "chamber_h10p2_W_np1_nt1", "chamber_walk", "chamber", "chamber_h10p2_C_np16_nt1", PIN_ONE)
add("tw", "chamber_h5p2_W_np1_nt1", "chamber_walk", "chamber", "chamber_h5p2_C_np1_nt1")


def record_of(set_name, case):
    records = json.load(open(os.path.join(PAPER_RUNS, set_name, "cases.json")))
    found = [r for r in records if r["name"] == case
             and r.get("opensn", {}).get("commit", "").startswith("42fea7481")]
    if len(found) != 1:
        raise RuntimeError(f"{set_name}:{case}: {len(found)} records at 42fea7481")
    return found[0]


def command_of(name):
    group, out_set, template_set, template, launch = CASES[name]
    record = record_of(template_set, template)
    variant = re.search(r"_([UCW])_np", name).group(1)
    ranks = int(re.search(r"_np(\d+)_", name).group(1))
    args = dict(record["args"], prefix=name, strategy=variant)
    command = record["command"].replace(OLD_EXE, EXE).replace(OLD_INPUTS, INPUTS)
    head, tail = command.split(EXE, 1)
    if launch is not None:
        head = launch + " "
    if f"-n {ranks} " not in head:
        raise RuntimeError(f"{name}: the launch prefix '{head}' does not start {ranks} processes")
    argv = shlex.split(head) + [EXE] + shlex.split(tail)
    for i in range(1, len(argv)):
        if argv[i - 1] == "--py":
            key = argv[i].split("=", 1)[0]
            argv[i] = f"{key}={json.dumps(args[key])}"
    if OLD_EXE in " ".join(argv) or OLD_INPUTS in " ".join(argv):
        raise RuntimeError(f"{name}: could not rewrite the command")
    return out_set, f"{template_set}:{template}", ranks, record["threads"], argv


def parse(text):
    phases, in_table, solver = {}, False, None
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


def cpu_seconds():
    """Busy processor-seconds of the whole machine since boot (/proc/stat)."""
    fields = [float(x) for x in open("/proc/stat").readline().split()[1:]]
    idle = fields[3] + fields[4]
    return (sum(fields[:8]) - idle) / os.sysconf("SC_CLK_TCK")


def busy_processors(seconds=5.0):
    a = cpu_seconds()
    time.sleep(seconds)
    return (cpu_seconds() - a) / seconds


def check_build():
    head = subprocess.run(["git", "-C", UNFOLD, "rev-parse", "--short=9", "HEAD"],
                          capture_output=True, text=True).stdout.strip()
    cache = open(os.path.join(UNFOLD, "build-oneapi", "CMakeCache.txt")).read()
    dirty = subprocess.run(["git", "-C", UNFOLD, "status", "--porcelain", "--untracked-files=no"],
                           capture_output=True, text=True).stdout.strip()
    if head != COMMIT or dirty:
        raise RuntimeError(f"{UNFOLD}: HEAD {head}, modified files: {dirty or 'none'}")
    if "oneapi/2026.2.0" not in cache or "icpx" not in cache \
            or "CMAKE_BUILD_TYPE:STRING=Release" not in cache:
        raise RuntimeError("build-oneapi is not the Release build with icpx of oneAPI 2026.2.0")
    return dict(commit=head, executable=EXE, mtime=time.strftime(
        "%Y-%m-%dT%H:%M:%S", time.localtime(os.path.getmtime(EXE))))


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--dry-run", action="store_true")
    parser.add_argument("--rep-offset", type=int, default=0)
    parser.add_argument("items", nargs="+")
    args = parser.parse_args()
    todo = []
    for item in args.items:
        key, _, reps = item.partition(":")
        names = [n for n, c in CASES.items() if c[0] == key] or [key]
        for name in names:
            if name not in CASES:
                raise SystemExit(f"unknown case or group: {name}")
            todo.append((name, int(reps) if reps else 3))
    build = check_build()
    os.makedirs(OUT_ROOT, exist_ok=True)
    for name, reps in todo:
        out_set, template, ranks, threads, argv = command_of(name)
        command = " ".join(shlex.quote(a) for a in argv)
        if args.dry_run:
            print(f"{name}  <- {template}\n  {command}")
            continue
        folder = os.path.join(OUT_ROOT, out_set)
        os.makedirs(folder, exist_ok=True)
        env = dict(os.environ, OPENSN_NUM_THREADS=str(threads))
        repetitions = []
        for rep in range(args.rep_offset, args.rep_offset + reps):
            log_path = os.path.join(folder, f"{name}.rep{rep}.log")
            if os.path.exists(log_path):
                raise SystemExit(f"{log_path} exists: use --rep-offset")
            waited = 0.0
            busy = busy_processors()
            while busy > IDLE_LIMIT and waited < IDLE_WAIT:
                time.sleep(25)
                waited += 30
                busy = busy_processors()
            if busy > IDLE_LIMIT:
                raise SystemExit(f"{name} rep {rep}: machine not idle ({busy:.2f} busy "
                                 f"processors after {waited:.0f} s); stopped")
            load = os.getloadavg()
            start, cpu0 = time.time(), cpu_seconds()
            own0 = resource.getrusage(resource.RUSAGE_CHILDREN)
            result = subprocess.run(["bash", "-c", MODULE + "exec " + command], cwd=folder,
                                    env=env, stdout=subprocess.PIPE, stderr=subprocess.STDOUT,
                                    text=True)
            wall = time.time() - start
            own1 = resource.getrusage(resource.RUSAGE_CHILDREN)
            total = (cpu_seconds() - cpu0) / wall
            own = (own1.ru_utime + own1.ru_stime - own0.ru_utime - own0.ru_stime) / wall
            with open(log_path, "w") as file:
                file.write(result.stdout)
            solver, phases = parse(result.stdout)
            repetitions.append(dict(
                rep=rep, start=time.strftime("%Y-%m-%dT%H:%M:%S", time.localtime(start)),
                returncode=result.returncode, waited_seconds=waited,
                busy_processors_before=round(busy, 3), load_before=load,
                own_processors_during=round(own, 3),
                other_processors_during=round(total - own, 3),
                wall=round(wall, 2), solver=solver, phases=phases))
            print(f"{name} rep {rep}: rc {result.returncode} solver {solver} wall {wall:.1f} "
                  f"busy before {busy:.2f} other during {total - own:.2f}", flush=True)
        good = [r for r in repetitions if r["returncode"] == 0 and r["solver"] is not None]
        entry = dict(case=f"{out_set}:{name}", template=template, ranks=ranks, threads=threads,
                     command=command, build=build,
                     best=min(good, key=lambda r: r["solver"]) if good else None,
                     repetitions=repetitions)
        with open(os.path.join(OUT_ROOT, "timing.jsonl"), "a") as file:
            file.write(json.dumps(entry) + "\n")


if __name__ == "__main__":
    main()
