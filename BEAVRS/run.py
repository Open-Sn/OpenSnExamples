# SPDX-FileCopyrightText: 2026 The OpenSn Authors <https://open-sn.github.io/opensn/>
# SPDX-License-Identifier: MIT

"""Run the BEAVRS GPU examples sequentially, one rank per GPU."""
import argparse
import os
from pathlib import Path
import shutil
import subprocess

from compare import REFERENCES, grid_options, report, select_cases


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("cases", nargs="*",
                        help="Default runs " + ", ".join(REFERENCES) + ". Optional study: g8_p1")
    parser.add_argument("--exe", default=os.getenv("OPENSN", "opensn"))
    parser.add_argument("--ranks", default=4, type=int)
    parser.add_argument("--pin-power", action="store_true",
                        help="Integrate pin power for mid and assembly228.")
    grid_options(parser)
    parser.add_argument("--output", type=Path, default=Path("results"))
    args = parser.parse_args()
    if args.pin_power:
        supported = ["mid", "assembly228"]
        if set(args.cases).difference(supported) or args.groups != 70 or args.nested:
            parser.error("--pin-power supports the default 70-group mid and assembly228 cases")
        args.cases = args.cases or supported
    cases = select_cases(parser, args)
    if args.ranks < 1:
        parser.error("Supply a positive rank count")
    exe = shutil.which(args.exe)
    if not exe:
        parser.error(f"OpenSn executable not found at {args.exe}")
    command = ["mpirun", "-np", str(args.ranks), str(Path(exe).absolute()), "-i",
               str(Path(__file__).resolve().with_name("beavrs.py")), "--suppress-color"]
    env = dict(os.environ, OMP_NUM_THREADS="1", OPENBLAS_NUM_THREADS="1", MKL_NUM_THREADS="1",
               VTK_SMP_MAX_THREADS="2")
    env["BEAVRS_P0"] = "0"
    env["BEAVRS_PIN_POWER"] = "1" if args.pin_power else "0"
    env["BEAVRS_NESTED"] = "1" if args.nested else "0"
    env["BEAVRS_GROUPS"] = str(args.groups)
    env.setdefault("OPENSN_NUM_THREADS", "6")
    for case in cases:
        if (args.output / case).exists():
            parser.error(f"{args.output / case} exists. Choose a fresh --output directory.")
    passed = []
    for case in cases:
        folder = args.output / case
        folder.mkdir(parents=True)
        env["BEAVRS_CASE"] = case
        log = folder / "run.log"
        print(f"Running {case} with {args.ranks} ranks. See {log}", flush=True)
        with log.open("x") as out:
            subprocess.run(command, env=env, cwd=folder, stdout=out, stderr=subprocess.STDOUT,
                           check=True)
        passed.append(report(folder / "result.json", case, args.groups, args.nested))
    if not all(passed):
        raise SystemExit(1)


if __name__ == "__main__":
    main()
