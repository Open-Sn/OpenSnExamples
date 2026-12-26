#!/usr/bin/env python3
"""Study of the switch of the angular quadrature of the volumetric source: reads the lines
"STUDY vol ..." of a log of the study build (run_volumetric_threshold.sh) and returns, for each
rank, its local time in the projection and its counts by region.

Regions (rho = distance of the quadrature point to the centre of the bounding sphere of radius
R): 0: rho <= R; 1: R < rho <= 1.05 R; 2: 1.05 R < rho <= 1.10 R; 3: 1.10 R < rho <= 1.25 R;
4: rho > 1.25 R; 5: quadrature points of the vacuum boundary faces (outflow).
Counts: points; generated (directions of the quadrature); missed_sphere (left out because the
ray misses the bounding sphere); hit_box / missed_box (rays that meet the sphere and meet or
miss the bounding box of the emitting cells and their images); traced (rays given to the hull
tracer; for face points only those leaving the domain); nonzero (traced rays with a non-zero
angular flux); segments, box_tests, triangle_tests (work of the hull tracer); nanoseconds.
The logger wraps long lines: the pieces of a rank are joined before they are read.
"""

import collections
import re

REGIONS = ["rho <= R", "R < rho <= 1.05 R", "1.05 R < rho <= 1.10 R", "1.10 R < rho <= 1.25 R",
           "rho > 1.25 R", "boundary face points"]
KEYS = ["points", "generated", "missed_sphere", "missed_box", "hit_box", "traced", "nonzero",
        "segments", "box_tests", "triangle_tests", "nanoseconds"]


def read(path):
    text = collections.defaultdict(str)
    for line in open(path, errors="replace"):
        match = re.match(r"\[(\d+)\]\s+\d+:\d+:[\d.]+\s(.*)", line)
        if match:
            text[int(match.group(1))] += " " + match.group(2).strip()
    seconds, counts = {}, {}
    for rank, content in text.items():
        found = re.search(r"STUDY vol rank \d+ cells (\d+) local seconds ([0-9.]+)", content)
        if found:
            seconds[rank] = (int(found.group(1)), float(found.group(2)))
        for found in re.finditer(r"STUDY vol rank \d+ region (\d) ((?:\s*[a-z_]+ \d+)+)", content):
            pairs = found.group(2).split()
            counts[rank, int(found.group(1))] = dict(zip(pairs[::2], map(int, pairs[1::2])))
    return seconds, counts


def totals(counts):
    result = [collections.Counter() for _ in REGIONS]
    for (rank, region), values in counts.items():
        result[region].update(values)
    return result


if __name__ == "__main__":
    import sys
    seconds, counts = read(sys.argv[1])
    local = [s for _, s in seconds.values()]
    print(f"ranks {len(local)}: local seconds min {min(local):.1f} "
          f"mean {sum(local) / len(local):.1f} "
          f"max {max(local):.1f}, max/mean {max(local) / (sum(local) / len(local)):.2f}")
    for region, c in zip(REGIONS, totals(counts)):
        if c["points"]:
            print(f"{region:24s} points {c['points']:9d} generated {c['generated']:11d} "
                  "missed sphere "
                  f"{c['missed_sphere']:10d} hit box {c['hit_box']:10d} traced {c['traced']:10d} "
                  f"nonzero {c['nonzero']:10d} tri tests {c['triangle_tests']:12d} "
                  f"s {c['nanoseconds'] / 1e9:8.1f} "
                  f"us/traced {c['nanoseconds'] / 1e3 / max(1, c['traced']):6.2f}")
