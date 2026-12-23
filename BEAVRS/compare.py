# SPDX-FileCopyrightText: 2026 The OpenSn Authors <https://open-sn.github.io/opensn/>
# SPDX-License-Identifier: MIT

"""Check converged OpenSn eigenvalues against continuous-energy OpenMC runs."""
import argparse
import csv
import json
import math
from pathlib import Path

ROOT = Path(__file__).resolve().parent
with (ROOT / "reference" / "keff.csv").open() as stream:
    REFERENCES = {row["case"]: (float(row["keff"]), float(row["std_dev"]))
                  for row in csv.DictReader(stream)}


def reference(case):
    return REFERENCES["g8" if case == "g8_p1" else case]


def grid_options(parser):
    parser.add_argument("--groups", type=int, choices=(24, 70), default=70,
                        help="70 by default. Use 24 for the assembly comparison.")
    parser.add_argument("--nested", action="store_true",
                        help="Use the diagnostic 70-group refinement of the 24 bands.")


def select_cases(parser, args):
    if args.nested and args.groups != 70:
        parser.error("--nested requires 70 groups")
    assemblies_only = args.groups == 24 or args.nested
    available = [c for c in REFERENCES if not assemblies_only or c not in ("mid", "tip")]
    defaults = available.copy()
    available.append("g8_p1")
    cases = args.cases or defaults
    if len(set(cases)) != len(cases) or set(cases).difference(available):
        names = ", ".join(available)
        parser.error(f"Choose unique {args.groups}-group case names from {names}")
    return cases


class AccuracyError(ValueError):
    """A completed solve missed the requested OpenMC agreement."""


def check_transport(result, case, groups=70, nested=False, p0=False):
    """Check transport convergence independently of the eigenvalue reference."""
    if result.get("p0", False) is not p0:
        raise ValueError(f"Wrong scattering model for {case}")
    if case not in ("assembly213", "assembly228") and result.get("xs_source") != "1d":
        raise ValueError(f"Missing 1D cross section provenance for {case}")
    if not 0 < result["keff"] < math.inf:
        raise ValueError(f"Invalid k for {case}")
    if result["nested"] is not nested:
        raise ValueError(f"Unexpected energy grid for {case}")
    if result["groups"] != groups:
        raise ValueError(f"Expected {groups} transport groups for {case}")
    if result["case"] != case or result["converged"] is not True:
        raise ValueError(f"Expected a converged {case} solve")
    if not 0 < result["applied"] <= result["iterations"]:
        raise ValueError(f"{case} has no valid CMFD correction count")
    if not 0 <= result["source_change"] <= 1.e-6:
        raise ValueError(f"{case} fission source failed to settle")
    table = result["balance"]
    production = table["production_rate"]
    leakage = table["outflow_rate"] - table["inflow_rate"]
    if not (0 < production < math.inf and 0 <= leakage < math.inf):
        raise ValueError(f"{case} has invalid production or leakage")
    residual = (production - table["absorption_rate"] - leakage) / production
    if not abs(residual) <= 1.e-5:
        raise ValueError(f"{case} relative neutron imbalance {residual:.3g} exceeds 1e-5")
    return residual


def check(result, case, groups=70, nested=False):
    """Return signed delta-k in pcm and the neutron imbalance per produced neutron."""
    residual = check_transport(result, case, groups, nested)
    delta = 1.e5 * (result["keff"] - reference(case)[0])
    if not abs(delta) <= 200:
        raise AccuracyError(f"{case} differs from OpenMC by {delta:+.2f} pcm (limit 200)")
    return delta, residual


def report(path, case, groups, nested):
    result = json.loads(path.read_text())
    try:
        delta, residual = check(result, case, groups, nested)
    except AccuracyError as error:
        print(error)
        return False
    ref, sigma = reference(case)
    print(f"{case:12} {groups} groups  OpenSn {result['keff']:.8f}"
          f"  OpenMC {ref:.8f} +/- {sigma:.8f}"
          f"  delta {delta:+.2f} pcm  balance {residual:+.2e}")
    return True


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("directory", type=Path, help="Output directory of run.py")
    parser.add_argument("cases", nargs="*", help=", ".join([*REFERENCES, "g8_p1"]))
    grid_options(parser)
    args = parser.parse_args()
    results = [report(args.directory / name / "result.json", name, args.groups, args.nested)
               for name in select_cases(parser, args)]
    if not all(results):
        raise SystemExit(1)
