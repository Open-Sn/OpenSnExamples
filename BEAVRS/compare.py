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


def select_cases(parser, args):
    cases = args.cases or list(REFERENCES)
    if len(set(cases)) != len(cases) or set(cases).difference(REFERENCES):
        parser.error(f"Choose unique cases from {', '.join(REFERENCES)}")
    return cases


class AccuracyError(ValueError):
    """A completed solve missed the requested OpenMC agreement."""


def check_transport(result, case):
    """Check transport convergence independently of the eigenvalue reference."""
    if result.get("p0", False) is not False:
        raise ValueError(f"Wrong scattering model for {case}")
    source = "1d+2d-absorber" if case in ("assembly228", "assembly213") else "1d"
    if result.get("xs_source") != source:
        raise ValueError(f"Incorrect cross section provenance for {case}")
    if case in ("assembly213", "assembly228"):
        coarse = 7128 if case == "assembly213" else 7047
        if (result.get("grid1_subdivisions") != 3 or result.get("cells") != 463770
                or result.get("coarse_cells") != coarse):
            raise ValueError(f"Incorrect H8 spacer mesh or CMFD overlay for {case}")
    if case == "g8":
        valid = (result.get("n_azimuthal_by_groupset") == [64, 32, 16, 24]
                 and result.get("cuts") == [0, 18, 35, 53, 70])
    else:
        valid = result.get("n_azimuthal") == 64
    if result.get("n_polar") != 8 or not valid:
        raise ValueError(f"Incorrect quadrature for {case}")
    if not 0 < result["keff"] < math.inf:
        raise ValueError(f"Invalid k for {case}")
    if result["nested"] is not False:
        raise ValueError(f"Unexpected energy grid for {case}")
    if result["groups"] != 70:
        raise ValueError(f"Expected 70 transport groups for {case}")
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


def check(result, case):
    """Return signed delta-k in pcm and the neutron imbalance per produced neutron."""
    residual = check_transport(result, case)
    delta = 1.e5 * (result["keff"] - REFERENCES[case][0])
    if not abs(delta) < 50:
        raise AccuracyError(
            f"{case} differs from OpenMC by {delta:+.2f} pcm (require |delta| < 50)"
        )
    return delta, residual


def report(path, case):
    result = json.loads(path.read_text())
    try:
        delta, residual = check(result, case)
    except AccuracyError as error:
        print(error)
        return False
    ref, sigma = REFERENCES[case]
    print(f"{case:12} 70 groups  OpenSn {result['keff']:.8f}"
          f"  OpenMC {ref:.8f} +/- {sigma:.8f}"
          f"  delta {delta:+.2f} pcm  balance {residual:+.2e}")
    return True


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("directory", type=Path, help="Output directory of run.py")
    parser.add_argument("cases", nargs="*", help=", ".join(REFERENCES))
    args = parser.parse_args()
    results = [report(args.directory / name / "result.json", name)
               for name in select_cases(parser, args)]
    if not all(results):
        raise SystemExit(1)
