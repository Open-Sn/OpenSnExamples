# SPDX-FileCopyrightText: 2026 The OpenSn Authors <https://open-sn.github.io/opensn/>
# SPDX-License-Identifier: MIT

"""Extract printed power-iteration samples from a run.py output tree."""
import csv
from pathlib import Path
import re
import sys

CASES = ("mid", "tip", "assembly228", "assembly213", "g8")
SAMPLE = re.compile(r"PI iteration = (\d+), k_eff = ([^,]+), k_eff_change = ([^,]+), "
                    r"fission_source_change = ([^,]+),")


def extract(paths, output):
    with output.open("w", newline="") as stream:
        rows = csv.writer(stream, lineterminator="\n")
        rows.writerow(["case", "iteration", "keff", "keff_change", "source_change"])
        for name, path in zip(CASES, paths, strict=True):
            log = path.read_text()
            samples = SAMPLE.findall(log)
            if not samples or not re.search("PI verification without acceleration.*passed", log):
                raise ValueError(f"{name} lacks a verified solution")
            for sample in samples:
                rows.writerow([name, *sample])


if __name__ == "__main__":
    directory = Path(sys.argv[1])
    extract([directory / c / "run.log" for c in CASES], Path("iterations.csv"))
