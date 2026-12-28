#!/usr/bin/env python3
# SPDX-License-Identifier: MIT
"""
Compare the OpenSn results of chamber.py with the OpenMC reference and the exact uncollided
flux.

Every quantity is per neutron of the whole source, the value of the whole chamber. OpenMC
tallies the 64 groups of the OpenSn library. The script prints, for each OpenSn result given:

- the uncollided flux in each block against the semi-analytic value computed with the
  group-0 total cross section of the library (uncollided_reference.py), and the uncollided
  flux of OpenMC against the value computed with the continuous-energy cross sections;
- the total and collided flux and the absorption, (n,2n), (n,gamma) and (n,alpha) rates in
  each block, and the leakage, against OpenMC, as relative differences and in standard errors of
  OpenMC;
- the RMS of the relative differences of the group spectra in each block, over the groups
  that hold at least 1% of the quantity and whose OpenMC standard error is below 5%;
- the RMS and largest relative difference along each line-out, the OpenSn values averaged over
  the bins of OpenMC, over the bins whose OpenMC standard error is below 10%; the radial
  line-outs start at 100 cm, and the arc is also given without the bins within 0.5 degrees of
  the edges of the beam;
- the RMS and largest relative difference of the uncollided flux of OpenSn along each line-out
  against the exact values at the same points, computed with the group-0 total cross section of
  the library, and for the arc also without the points within 0.5 degrees of the edges of the
  beam;
- the standard deviation, over the air points of the (r, z) map, of the natural logarithm of
  the ratio of the total flux of OpenSn to that of OpenMC, a measure of the ray effects.

With --sn-only FILE, the result of the sn_only stage of chamber.py (discrete ordinates without
the uncollided flux) is compared with the first OpenSn result given: the block integrals, and
the flux beyond the shield along the port axis and across the beam.

With --check TOL the script exits with an error if a total flux in a block or the leakage
differs from OpenMC by more than TOL (relative), if an uncollided block integral differs from
the semi-analytic value by more than TOL, if one of these differences is not finite, or if an
OpenSn result is not marked as converged. For example:

    python3 compare_openmc.py --openmc openmc_seed20261113/results.json \\
        --opensn chamber_medium --check 0.05
"""

import argparse
import json
import math
import sys

import numpy as np

import chamber_geometry as geometry

BLOCKS = list(geometry.BLOCKS.values())
# Angle (degrees) between the axis of the 23.5 degree port and the edge of its beam on the arc
# of radius 650 cm: the beam edge is near the cone at the distance (port radius) t / 525 cm from
# the axis, t being the distance from the centre along the axis.
ARC_BEAM_EDGE = math.degrees(math.atan(geometry.BEAM_PORT_RADIUS / 525.0))
# The radial line-outs are compared from this radius (cm): nearer the source a 10 cm bin of
# OpenMC and the average of the OpenSn points inside it weight the 1/r^2 flux differently.
LINE_START = 100.0


def load(path):
    with open(path) as stream:
        return json.load(stream)


def bin_average(points_x, values, bin_edges):
    """Average of point values inside each bin."""
    points_x, values = np.asarray(points_x), np.asarray(values)
    result = np.full(len(bin_edges) - 1, np.nan)
    for i in range(len(bin_edges) - 1):
        inside = (points_x >= bin_edges[i]) & (points_x < bin_edges[i + 1])
        if np.any(inside):
            result[i] = values[inside].mean()
    return result


def compare(name, openmc, opensn, uncollided, exact):
    """Print the comparison of one OpenSn configuration; return the checked differences."""
    library = opensn["library"]
    checked = {}
    print(f"\n=== {name}: library {library}, mesh {opensn['mesh_file']}, "
          f"{opensn['quadrature']['n_polar'] * opensn['quadrature']['n_azimuthal']} directions, "
          f"{opensn['ranks']} ranks, {opensn['seconds']:.0f} s")
    exact_lib = exact[f"materials_{library}.h5"]
    exact_ce = exact["continuous_energy"]
    print(f"{'Uncollided flux [cm]':24s} {'OpenSn':>12s} {'exact (lib)':>12s} {'diff':>8s} "
          f"{'OpenMC':>12s} {'exact (CE)':>12s} {'diff':>8s} {'in sigma':>8s}")
    for block in BLOCKS:
        ours = sum(uncollided["regions"][block]["flux"])
        reference = exact_lib["regions"][block]
        mc, mc_error = openmc["uncollided"][block]["flux"]
        checked[f"uncollided {block}"] = ours / reference - 1.0
        print(f"{block:24s} {ours:12.5e} {reference:12.5e} {ours / reference - 1:+8.2%} "
              f"{mc:12.5e} {exact_ce['regions'][block]:12.5e} "
              f"{mc / exact_ce['regions'][block] - 1:+8.2%} "
              f"{(mc - exact_ce['regions'][block]) / mc_error:+8.1f}")

    print(f"{'Block':17s} {'quantity':>10s} {'OpenSn':>12s} {'OpenMC':>12s} {'+-':>8s} "
          f"{'diff':>8s} {'in sigma':>8s} {'spectrum RMS':>12s}")
    for block in BLOCKS:
        for quantity, label in (("flux", "total"), ("collided", "collided"),
                                ("absorption", "absorption"), ("n2n", "(n,2n)"),
                                ("ngamma", "(n,gamma)"), ("nalpha", "(n,alpha)")):
            if quantity == "collided":
                ours_groups = (np.asarray(opensn["regions"][block]["flux"])
                               - np.asarray(uncollided["regions"][block]["flux"]))
                source = openmc["collided"][block]["flux_groups"]
            else:
                ours_groups = np.asarray(opensn["regions"][block][quantity])
                source = openmc["total"][block][f"{quantity}_groups"]
            mc_groups, mc_errors = (np.asarray(v) for v in source)
            ours, mc = ours_groups.sum(), mc_groups.sum()
            mc_error = math.sqrt(np.sum(mc_errors**2))
            if mc == 0.0:
                continue
            good = ((mc_groups > 0.01 * mc_groups.sum())
                    & (mc_errors < 0.05 * np.abs(mc_groups)))
            rms = (math.sqrt(np.mean((ours_groups[good] / mc_groups[good] - 1.0)**2))
                   if np.any(good) else float("nan"))
            if quantity == "flux":
                checked[f"total flux {block}"] = ours / mc - 1.0
            print(f"{block:17s} {label:>10s} {ours:12.5e} {mc:12.5e} {mc_error:8.1e} "
                  f"{ours / mc - 1:+8.2%} {(ours - mc) / mc_error:+8.1f} {rms:12.2%}")
    ours = sum(opensn["leakage_groups"])
    mc, mc_error = openmc["total"]["leakage"]
    checked["leakage"] = ours / mc - 1.0
    print(f"{'leakage':17s} {'':>10s} {ours:12.5e} {mc:12.5e} {mc_error:8.1e} "
          f"{ours / mc - 1:+8.2%} {(ours - mc) / mc_error:+8.1f}")

    print(f"{'Line-out':10s} {'part':>10s} {'bins':>5s} {'RMS diff':>9s} {'max diff':>9s}")
    abscissae = openmc["line_abscissae"]
    for line, (x, _) in geometry.line_points().items():
        centres = np.asarray(abscissae[line])
        width = centres[1] - centres[0]
        edges_x = np.concatenate([centres - 0.5 * width, [centres[-1] + 0.5 * width]])
        for part in ("total", "uncollided"):
            source = opensn if part == "total" else uncollided
            ours_points = np.asarray(source["lines"][line]).sum(axis=1)
            ours = bin_average(x, ours_points, edges_x)
            mc, mc_error = (np.asarray(v) for v in openmc[part]["lines"][line])
            good = np.isfinite(ours) & (mc > 0) & (mc_error < 0.1 * mc)
            if line != "arc":
                good &= centres >= LINE_START
            if not np.any(good):
                continue
            difference = ours[good] / mc[good] - 1.0
            print(f"{line:10s} {part:>10s} {int(good.sum()):5d} "
                  f"{math.sqrt(np.mean(difference**2)):9.2%} {np.max(np.abs(difference)):9.2%}")
            if line == "arc":
                # The beam edges are near 2.7 degrees from the axis at 650 cm: the bins within
                # 0.5 degrees of them are left out.
                away = good & (np.abs(np.abs(centres) - ARC_BEAM_EDGE) > 0.5)
                difference = ours[away] / mc[away] - 1.0
                print(f"{'  no edges':10s} {part:>10s} {int(away.sum()):5d} "
                      f"{math.sqrt(np.mean(difference**2)):9.2%} "
                      f"{np.max(np.abs(difference)):9.2%}")
    print(f"{'Line-out':10s} {'uncollided vs exact (library sigma_t)':>40s} {'RMS diff':>9s} "
          f"{'max diff':>9s} {'in beam (>1% of max): RMS':>26s}")
    for line, (x, _) in geometry.line_points().items():
        ours = np.asarray(uncollided["lines"][line]).sum(axis=1)
        reference = np.asarray(exact_lib["lines"][line])
        good = reference > 1.0e-6 * reference.max()
        difference = ours[good] / reference[good] - 1.0
        beam = reference > 1.0e-2 * reference.max()
        beam_difference = ours[beam] / reference[beam] - 1.0
        print(f"{line:10s} {int(good.sum()):40d} {math.sqrt(np.mean(difference**2)):9.2%} "
              f"{np.max(np.abs(difference)):9.2%} {math.sqrt(np.mean(beam_difference**2)):26.2%}")
        if line == "arc":
            away = good & (np.abs(np.abs(np.asarray(x)) - ARC_BEAM_EDGE) > 0.5)
            difference = ours[away] / reference[away] - 1.0
            print(f"{'  no edges':10s} {int(away.sum()):40d} "
                  f"{math.sqrt(np.mean(difference**2)):9.2%} {np.max(np.abs(difference)):9.2%}")

    if "map" in opensn:
        ours = np.asarray(opensn["map"]).sum(axis=2)  # [z, r], z > 0
        mc = np.asarray(openmc["total"]["map"][0])  # [z, r], z from -800 to 800
        half = mc.shape[0] // 2
        mc = 0.5 * (mc[half:] + mc[:half][::-1])  # the two halves are equivalent
        r_edges = np.asarray(openmc["map_grid"]["r"])
        z_edges = np.asarray(openmc["map_grid"]["z"])[half:]
        radius = np.hypot(*np.meshgrid(0.5 * (r_edges[1:] + r_edges[:-1]),
                                       0.5 * (z_edges[1:] + z_edges[:-1])))
        air = (radius > geometry.R_SHIELD) & (ours > 0) & (mc > 0)
        print(f"Air points of the map: {int(air.sum())}, standard deviation of "
              f"ln(OpenSn / OpenMC) {np.log(ours[air] / mc[air]).std():.3f}")
    return checked


def compare_sn_only(name, opensn, sn_only):
    """Print discrete ordinates alone against the uncollided + collided result."""
    print(f"\n=== discrete ordinates alone ({sn_only['mesh_file']}, "
          f"{sn_only['quadrature']['n_polar'] * sn_only['quadrature']['n_azimuthal']} "
          f"directions) against uncollided + collided ({name})")
    for block in BLOCKS:
        ratio = sum(sn_only["regions"][block]["flux"]) / sum(opensn["regions"][block]["flux"])
        print(f"{block:17s} total flux {ratio - 1.0:+8.2%}")
    print(f"{'leakage':17s}            "
          f"{sum(sn_only['leakage_groups']) / sum(opensn['leakage_groups']) - 1.0:+8.2%}")
    # Along the port axis beyond the shield: the ratio of the two results.
    x = np.asarray(geometry.line_points()["port"][0])
    keep = x > geometry.R_SHIELD
    x = x[keep]
    ratio = (np.asarray(sn_only["lines"]["port"]).sum(axis=1)[keep]
             / np.asarray(opensn["lines"]["port"]).sum(axis=1)[keep])
    low, high, at_700 = np.argmin(ratio), np.argmax(ratio), np.argmin(np.abs(x - 700.0))
    print(f"port axis beyond the shield, ratio to uncollided + collided: {ratio[low]:.2f} at "
          f"{x[low]:.0f} cm to {ratio[high]:.2f} at {x[high]:.0f} cm; {ratio[at_700]:.2f} at "
          f"{x[at_700]:.0f} cm; {int(np.sum(ratio < 0.0))} of {len(x)} points negative")
    # Across the beam: values against the uncollided + collided flux on the axis of the port,
    # because the ratio at each point is not defined where that flux is close to zero.
    x = np.asarray(geometry.line_points()["arc"][0])
    alone = np.asarray(sn_only["lines"]["arc"]).sum(axis=1)
    axis = np.asarray(opensn["lines"]["arc"]).sum(axis=1)[np.argmin(np.abs(x))]
    low, high = np.argmin(alone), np.argmax(alone)
    above = x[alone > 0.5 * alone[high]]
    print(f"across the beam, against the uncollided + collided flux on the axis ({axis:.3e}): "
          f"largest {alone[high] / axis:.2f} at {x[high]:+.1f} degrees, on the axis "
          f"{alone[np.argmin(np.abs(x))] / axis:.2f}, lowest {alone[low] / axis:+.2f} at "
          f"{x[low]:+.1f} degrees; above half of its largest value from {above[0]:+.1f} to "
          f"{above[-1]:+.1f} degrees (beam edges at {-ARC_BEAM_EDGE:+.1f} and "
          f"{ARC_BEAM_EDGE:+.1f} degrees)")


def main():
    parser = argparse.ArgumentParser(description=__doc__,
                                     formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--openmc", required=True, help="results.json of openmc_reference.py")
    parser.add_argument("--opensn", nargs="+", required=True,
                        help="Prefixes of chamber.py outputs (<prefix>_results.json and "
                             "<prefix>_uncollided.json)")
    parser.add_argument("--exact", default="uncollided_reference.json")
    parser.add_argument("--sn-only", default=None,
                        help="<prefix>_sn_only.json of chamber.py, compared with the first "
                             "prefix of --opensn")
    parser.add_argument("--check", type=float, default=None,
                        help="Largest relative difference allowed in the checked quantities")
    args = parser.parse_args()

    openmc = load(args.openmc)
    exact = load(args.exact)
    failures = []
    for prefix in args.opensn:
        opensn = load(f"{prefix}_results.json")
        uncollided = load(f"{prefix}_uncollided.json")
        checked = compare(prefix, openmc, opensn, uncollided, exact)
        if args.check is not None:
            if not opensn.get("converged", False):
                failures.append(f"{prefix}: not marked as converged")
            failures += [f"{prefix}: {k} {v:+.2%}" for k, v in checked.items()
                         if not math.isfinite(v) or abs(v) > args.check]
    if args.sn_only:
        sn_only = load(args.sn_only)
        compare_sn_only(args.opensn[0], load(f"{args.opensn[0]}_results.json"), sn_only)
        if args.check is not None and not sn_only.get("converged", False):
            failures.append(f"{args.sn_only}: not marked as converged")
    if args.check is not None:
        if failures:
            print("\nCheck failed:\n  " + "\n  ".join(failures))
            sys.exit(1)
        print("\nCheck passed: every result is converged and every checked difference is at most "
              f"{args.check:.1%}.")


if __name__ == "__main__":
    main()
