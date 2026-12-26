#!/usr/bin/env python3
"""Adds the error norms of the polyhedral dog-leg mesh P to data/dogleg_49d968252 (2026-12-10).

usage: add_polyhedral_errors.py [RUNS]

The reduction of 49d968252 computed error norms on tetrahedra only. reduce_campaign.py now
integrates them on the polyhedra of P too (polyhedral_error_terms), from the faces of its
OpenFOAM mesh; scripts/check_polyhedral_errors.py checks that routine. This script applies it
to the P records of cases.json without reducing the other meshes again:

- each P flux file of RUNS (default: the mirror of the paper update, whose dogleg/ files are
  those of the 49d968252 campaign) must have the flux hash of its record;
- the fields the record already has must come out the same;
- the new fields (relative_l2, cells_by_region, cell_error_quantiles, cell_error_max,
  squared_error_share) go where reduce_campaign.py puts them, after file_balance;
- cell_errors_P.csv is written as reduce_campaign.py writes the histograms of the other meshes.
"""

import json
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.dirname(HERE))

import campaign_io as io  # noqa: E402
import reduce_campaign as rc  # noqa: E402

MESH = "P"
RUNS = sys.argv[1] if len(sys.argv) > 1 else os.path.expanduser(
    "~/repo/hull-paper-update/timing/mirror/runs")
DATA = os.path.join(rc.REPO, "data", "dogleg_49d968252")


def main():
    path = os.path.join(DATA, "cases.json")
    cases = json.load(open(path))
    computed, extras = {}, {}
    for index, record in enumerate(cases):
        if record["mesh"] != MESH or record["groups"] != 1:
            continue
        prefix = os.path.join(RUNS, record["set"], record["name"])
        assert io.ordered_flux_sha256(prefix + ".h5") == record["flux_sha256"], record["name"]
        if record["flux_sha256"] not in computed:
            computed[record["flux_sha256"]] = rc.dog_leg_accuracy(prefix, MESH)
        numbers, extra = computed[record["flux_sha256"]]
        extras.setdefault(record["strategy"], extra)
        new = [key for key in numbers if key not in record]
        for key in numbers:
            if key in record:
                assert record[key] == numbers[key], (record["name"], key)
        updated = {}
        for key, value in record.items():
            updated[key] = value
            if key == "file_balance":
                updated.update({key: numbers[key] for key in new})
        assert set(new) <= set(updated)
        cases[index] = updated
        print("updated", record["name"], "with", ", ".join(new))
    with open(path, "w") as file:
        json.dump(cases, file, indent=1)

    available = [k for k in "ABCW" if "histogram" in extras.get(k, {})]
    rows = [[f"{rc.ERROR_BINS[n]:.6e}", f"{rc.ERROR_BINS[n + 1]:.6e}"]
            + [int(extras[k]["histogram"][n]) for k in available]
            for n in range(len(rc.ERROR_BINS) - 1)]
    rc.write_csv(os.path.join(DATA, f"cell_errors_{MESH}.csv"),
                 ["bin_low", "bin_high"] + [f"cells_{k}" for k in available], rows)


if __name__ == "__main__":
    main()
