#!/usr/bin/env python3
"""Study of the switch of the angular quadrature of the volumetric source: the angular integral
at single points, before any finite element projection.

Kobayashi problem 3, case i. The scalar flux at a point r is the integral over the directions of
the angular flux, which along a ray from r towards the unfolded source cube [-10, 10]^3 is

    psi = q / (4 pi) exp(-tau(r, p)) (1 - exp(-sigma chord)) / sigma,

with p the point where the ray enters the cube, tau the optical depth from r to p (duct and
shield, kobayashi_reference.optical_depth) and chord the length of the ray in the cube. This is
the integrand that OpenSn integrates piece by piece along the hull crossings.

quadrature() repeats VolumetricDirections of uncollided_problem.cc (OpenSn 49d968252): the
bounding sphere of radius R = 10 sqrt(3) (1 + 1e-9) centred at the origin; within alpha R a
product rule on the whole sphere (Gauss-Legendre in the cosine about the z axis, equal weights
in azimuth); beyond, the same rule on the cone that holds the sphere, about the direction to the
centre. Directions whose ray misses the sphere are left out.

The reference is kobayashi_reference.flux, which integrates over the faces of the source cube
and uses no angular quadrature.

Steps (python3 volumetric_pointwise.py STEP ...), files in data/volumetric_threshold_49d968252/:
  lines     pointwise_lines.csv: points at chosen rho / R along seven orientations
  shell     pointwise_shell_sample.csv, pointwise_shell_summary.csv: random points of the shell
            R < rho <= 1.5 R of the first octant
  solid     solid_angle_check.csv: weight of the directions that meet the sphere, against
            2 pi (1 - sqrt(1 - (R / rho)^2))
  opensn    opensn_points_vs_replica.csv, opensn_points_error.csv: the flux that OpenSn computed
            at its own quadrature points (files qp_A.*, qp_D.* of the runs A_stats and D_stats)
            against this replica and against the reference; solid_angle_opensn_points.csv:
            the directions OpenSn traced at its points of the shell against the theoretical
            fraction, by count and by weight (POINTWISE_PROCESSES sets the processes used)
  jump      switch_jump.csv, from pointwise_lines.csv: change of the relative error of the
            angular integral across the switching surface, at 1.25 R and at R
"""

import csv
import glob
import math
import os
import sys

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
REPO = os.path.dirname(os.path.dirname(HERE))
sys.path.insert(0, HERE)
import kobayashi_reference as k  # noqa: E402

OUT = os.path.join(REPO, "data", "volumetric_threshold_49d968252")
RUNS = os.path.join(REPO, "runs", "volumetric_threshold")
H = k.SOURCE_HALF
R = H * math.sqrt(3.0) * (1.0 + 1.0e-9)
DOMAIN = np.array([60.0, 100.0, 60.0])
_GL = {}


def gauss(n):
    if n not in _GL:
        _GL[n] = np.polynomial.legendre.leggauss(n)
    return _GL[n]


def quadrature(point, kind, polar, azimuthal):
    """Directions towards the source and weights at a point, as VolumetricDirections.

    kind: "sphere" (z axis, all directions) or "cone" (about the direction to the centre).
    Returns the directions kept, their weights, and the number generated.
    """
    point = np.asarray(point, dtype=float)
    to_center = -point
    distance = np.linalg.norm(point)
    axis, lowest = np.array([0.0, 0.0, 1.0]), -1.0
    if kind == "cone":
        axis = to_center / distance
        lowest = math.sqrt(max(0.0, 1.0 - (R / distance) ** 2))
    helper = np.array([1.0, 0.0, 0.0]) if abs(axis[0]) < 0.9 else np.array([0.0, 1.0, 0.0])
    e1 = np.cross(axis, helper)
    e1 /= np.linalg.norm(e1)
    e2 = np.cross(axis, e1)
    x, w = gauss(polar)
    half = 0.5 * (1.0 - lowest)
    mu = lowest + half * (x + 1.0)
    sine = np.sqrt(np.maximum(0.0, 1.0 - mu * mu))
    angle = (np.arange(azimuthal) + 0.5) * (2.0 * math.pi / azimuthal)
    toward = (mu[:, None, None] * axis[None, None, :]
              + sine[:, None, None] * (np.cos(angle)[None, :, None] * e1[None, None, :]
                                       + np.sin(angle)[None, :, None] * e2[None, None, :]))
    toward = toward.reshape(-1, 3)
    weights = np.repeat(w * half * (2.0 * math.pi / azimuthal), azimuthal)
    along = toward @ to_center
    discriminant = R * R - (distance * distance - along * along)
    keep = discriminant > 0.0
    keep[keep] &= (along[keep] + np.sqrt(discriminant[keep])) > 0.0
    return toward[keep], weights[keep], len(toward)


def angular_flux(point, toward):
    """psi along each direction; zero where the ray misses the source cube."""
    point = np.asarray(point, dtype=float)
    with np.errstate(divide="ignore", invalid="ignore"):
        t0 = (-H - point[None, :]) / toward
        t1 = (H - point[None, :]) / toward
    flat = toward == 0.0
    inside = (point >= -H) & (point <= H)
    near = np.where(flat, np.where(inside[None, :], -np.inf, np.inf), np.minimum(t0, t1))
    far = np.where(flat, np.where(inside[None, :], np.inf, -np.inf), np.maximum(t0, t1))
    enter = np.maximum(near.max(axis=1), 0.0)
    leave = far.min(axis=1)
    hit = leave > enter
    psi = np.zeros(len(toward))
    if hit.any():
        entry = point[None, :] + enter[hit, None] * toward[hit]
        tau = np.where(enter[hit] > 0.0, k.optical_depth(point, entry), 0.0)
        chord = leave[hit] - enter[hit]
        psi[hit] = (k.SOURCE_DENSITY / (4.0 * math.pi) * np.exp(-tau)
                    * -np.expm1(-k.SIGMA_SOURCE * chord) / k.SIGMA_SOURCE)
    return psi, hit


def flux(point, kind, polar, azimuthal):
    toward, weights, generated = quadrature(point, kind, polar, azimuthal)
    psi, hit = angular_flux(point, toward)
    return float(weights @ psi), generated, len(toward), int(hit.sum())


RULES = [("sphere_32x64", "sphere", 32, 64), ("cone_16x32", "cone", 16, 32),
         ("cone_24x48", "cone", 24, 48), ("cone_32x64", "cone", 32, 64),
         ("sphere_64x128", "sphere", 64, 128), ("cone_8x16", "cone", 8, 16)]
ORIENTATIONS = {
    "face normal (1,0,0)": (1.0, 0.0, 0.0),
    "face normal (0,1,0), into the duct": (0.0, 1.0, 0.0),
    "edge (1,1,0)": (1.0, 1.0, 0.0),
    "corner (1,1,1)": (1.0, 1.0, 1.0),
    "generic (3,2,1)": (3.0, 2.0, 1.0),
    "generic (1,4,2)": (1.0, 4.0, 2.0),
    "near a reflecting plane (5,5,0.2)": (5.0, 5.0, 0.2),
}
RATIOS = [1.0005, 1.005, 1.02, 1.05, 1.075, 1.10, 1.15, 1.20, 1.2499, 1.2501, 1.30, 1.40, 1.50,
          2.0, 3.0]


def write(name, header, rows):
    os.makedirs(OUT, exist_ok=True)
    with open(os.path.join(OUT, name), "w", newline="") as file:
        writer = csv.writer(file, lineterminator="\n")
        writer.writerow(header)
        writer.writerows(rows)
    print("wrote", name, len(rows), "rows", flush=True)


def evaluate(point):
    reference = k.flux(point)
    values = []
    for name, kind, polar, azimuthal in RULES:
        value, generated, kept, hit = flux(point, kind, polar, azimuthal)
        values += [f"{value:.10e}", f"{value / reference - 1.0:+.4e}", generated, kept, hit]
    return reference, values


RULE_COLUMNS = [f"{name}_{suffix}" for name, *_ in RULES
                for suffix in ("flux", "rel_error", "generated", "meet_sphere", "meet_source")]


def lines():
    rows = []
    for label, vector in ORIENTATIONS.items():
        unit = np.array(vector) / np.linalg.norm(vector)
        for ratio in RATIOS:
            point = ratio * R * unit
            if np.any(point > DOMAIN):
                continue
            reference, values = evaluate(point)
            rows.append([label, ratio, *[f"{c:.6f}" for c in point], f"{reference:.10e}"] + values)
        print("  ", label, flush=True)
    write("pointwise_lines.csv", ["orientation", "rho_over_R", "x_cm", "y_cm", "z_cm",
                                  "reference_flux"] + RULE_COLUMNS, rows)


def shell(count=1500, seed=20261220):
    rng = np.random.default_rng(seed)
    rows, errors = [], []
    while len(rows) < count:
        unit = np.abs(rng.normal(size=3))
        unit /= np.linalg.norm(unit)
        ratio = 1.0 + 0.5 * rng.random()
        point = ratio * R * unit
        reference, values = evaluate(point)
        rows.append([f"{ratio:.6f}", *[f"{c:.6f}" for c in point], f"{reference:.10e}"] + values)
        errors.append([ratio] + [float(values[5 * i + 1]) for i in range(len(RULES))])
        if len(rows) % 250 == 0:
            print("  ", len(rows), flush=True)
    write("pointwise_shell_sample.csv", ["rho_over_R", "x_cm", "y_cm", "z_cm", "reference_flux"]
          + RULE_COLUMNS, rows)
    errors = np.array(errors)
    rows = []
    for low, high in ((1.0, 1.05), (1.05, 1.10), (1.10, 1.25), (1.25, 1.5)):
        pick = (errors[:, 0] > low) & (errors[:, 0] <= high)
        for i, (name, *_) in enumerate(RULES):
            e = np.abs(errors[pick, i + 1])
            rows.append([f"{low} < rho/R <= {high}", int(pick.sum()), name, f"{e.max():.4e}",
                         f"{np.quantile(e, 0.95):.4e}", f"{np.median(e):.4e}",
                         f"{np.sqrt((e**2).mean()):.4e}", f"{errors[pick, i + 1].mean():+.4e}"])
    write("pointwise_shell_summary.csv",
          ["shell", "points", "rule", "max_abs_rel_error", "p95_abs_rel_error",
           "median_abs_rel_error", "rms_rel_error", "mean_signed_rel_error"], rows)


def solid():
    rows = []
    rng = np.random.default_rng(1)
    for ratio in (1.001, 1.01, 1.05, 1.10, 1.25, 1.5, 2.0):
        theory = 0.5 * (1.0 - math.sqrt(1.0 - 1.0 / ratio**2))
        for trial in range(4):
            unit = np.abs(rng.normal(size=3))
            unit /= np.linalg.norm(unit)
            point = ratio * R * unit
            toward, weights, generated = quadrature(point, "sphere", 32, 64)
            psi, hit = angular_flux(point, toward)
            cone_toward, cone_weights, cone_generated = quadrature(point, "cone", 16, 32)
            cone_psi, cone_hit = angular_flux(point, cone_toward)
            rows.append([ratio, trial, f"{theory:.6f}", f"{weights.sum() / (4 * math.pi):.6f}",
                         f"{len(toward) / generated:.6f}",
                         f"{weights[hit].sum() / (4 * math.pi):.6f}",
                         f"{hit.sum() / generated:.6f}",
                         f"{cone_weights.sum() / (4 * math.pi):.6f}",
                         f"{cone_hit.sum() / cone_generated:.6f}"])
    write("solid_angle_check.csv",
          ["rho_over_R", "trial", "theory_fraction_of_4pi_of_the_sphere",
           "sphere_rule_weight_fraction_meeting_the_sphere",
           "sphere_rule_count_fraction_meeting_the_sphere",
           "sphere_rule_weight_fraction_meeting_the_source",
           "sphere_rule_count_fraction_meeting_the_source",
           "cone_rule_weight_fraction", "cone_rule_count_fraction_meeting_the_source"], rows)


def read_points(prefix):
    data = [np.fromfile(path).reshape(-1, 8) for path in sorted(glob.glob(prefix + ".*"))]
    return np.concatenate([d for d in data if len(d)])


def _one_point(point):
    """Reference flux and the replica of the rule of each switching factor at one point."""
    ratio = np.linalg.norm(point) / R
    reference = k.flux(point)
    near = ratio <= 1.25
    replica_a = flux(point, "sphere" if near else "cone", *((32, 64) if near else (16, 32)))[0]
    near = ratio <= 1.0
    replica_d = flux(point, "sphere" if near else "cone", *((32, 64) if near else (16, 32)))[0]
    _, weights, generated = quadrature(point, "sphere", 32, 64)
    theory = 0.5 * (1.0 - math.sqrt(max(0.0, 1.0 - 1.0 / ratio**2))) if ratio > 1.0 else 1.0
    return reference, replica_a, replica_d, len(weights), weights.sum() / (4.0 * math.pi), theory


def opensn(sample=4000, seed=7):
    """Columns of the point files: x, y, z, flux, rays traced, rays non-zero, cell id, JxW."""
    import multiprocessing
    a = read_points(os.path.join(RUNS, "A_stats", "T3", "qp_A"))
    d = read_points(os.path.join(RUNS, "D_stats", "T3", "qp_D"))
    assert np.array_equal(a[:, :3], d[:, :3])
    ratio = np.linalg.norm(a[:, :3], axis=1) / R
    print("points within 2.5 R:", len(a), "; in the shell R < rho <= 1.25 R:",
          int(((ratio > 1) & (ratio <= 1.25)).sum()))
    rng = np.random.default_rng(seed)
    in_shell = np.nonzero((ratio > 1.0) & (ratio <= 1.25))[0]
    inside = np.nonzero(ratio <= 1.0)[0]
    beyond = np.nonzero((ratio > 1.25) & (ratio <= 2.5))[0]
    pick = np.concatenate([rng.choice(in_shell, min(sample, len(in_shell)), replace=False),
                           rng.choice(inside, min(sample // 4, len(inside)), replace=False),
                           rng.choice(beyond, min(sample // 2, len(beyond)), replace=False)])
    with multiprocessing.Pool(int(os.environ.get("POINTWISE_PROCESSES", "1"))) as pool:
        computed = pool.map(_one_point, [a[i, :3] for i in pick], chunksize=20)
    rows, table = [], []
    fractions = []
    for i, (reference, replica_a, replica_d, kept, weight, theory) in zip(pick, computed):
        if 1.0 < ratio[i] <= 1.25:
            fractions.append([ratio[i], a[i, 4], kept, a[i, 4] / 2048.0, weight, theory])
        point = a[i, :3]
        rows.append([f"{ratio[i]:.6f}", *[f"{c:.6f}" for c in point], f"{reference:.10e}",
                     f"{a[i, 3]:.10e}", f"{d[i, 3]:.10e}", int(a[i, 4]), int(d[i, 4]),
                     f"{a[i, 3] / replica_a - 1.0:+.3e}", f"{d[i, 3] / replica_d - 1.0:+.3e}",
                     f"{a[i, 3] / reference - 1.0:+.4e}", f"{d[i, 3] / reference - 1.0:+.4e}"])
        table.append([ratio[i], a[i, 3] / replica_a - 1, d[i, 3] / replica_d - 1,
                      a[i, 3] / reference - 1, d[i, 3] / reference - 1, a[i, 4], d[i, 4]])
    write("opensn_points_vs_replica.csv",
          ["rho_over_R", "x_cm", "y_cm", "z_cm", "reference_flux", "opensn_flux_alpha_1.25",
           "opensn_flux_alpha_1.00", "rays_traced_alpha_1.25", "rays_traced_alpha_1.00",
           "opensn_over_replica_minus_1_alpha_1.25", "opensn_over_replica_minus_1_alpha_1.00",
           "rel_error_alpha_1.25", "rel_error_alpha_1.00"], rows)
    fractions = np.array(fractions)
    rows = []
    for low, high in ((1.0, 1.05), (1.05, 1.10), (1.10, 1.25), (1.0, 1.25)):
        f = fractions[(fractions[:, 0] > low) & (fractions[:, 0] <= high)]
        rows.append([low, high, len(f), int((f[:, 1] == f[:, 2]).sum()), f"{f[:, 3].mean():.5f}",
                     f"{f[:, 4].mean():.5f}", f"{f[:, 5].mean():.5f}",
                     f"{np.abs(f[:, 4] / f[:, 5] - 1).max():.3e}",
                     f"{np.abs(f[:, 3] / f[:, 5] - 1).max():.3e}"])
    write("solid_angle_opensn_points.csv",
          ["rho_over_R_above", "rho_over_R_up_to", "points_sampled",
           "points_where_the_replica_keeps_as_many_directions_as_opensn_traced",
           "mean_fraction_of_the_2048_directions_traced_by_opensn",
           "mean_weight_fraction_of_the_kept_directions", "mean_theoretical_fraction",
           "max_abs_weight_fraction_over_theory_minus_1",
           "max_abs_count_fraction_over_theory_minus_1"],
          rows)
    table = np.array(table)
    rows = []
    edges = [0.0, 1.0, 1.02, 1.05, 1.10, 1.15, 1.20, 1.25, 1.30, 1.40, 1.60, 2.0, 2.5]
    for low, high in zip(edges[:-1], edges[1:]):
        pick = (table[:, 0] > low) & (table[:, 0] <= high)
        if not pick.any():
            continue
        row = [low, high, int(pick.sum())]
        for column in (3, 4):
            e = np.abs(table[pick, column])
            row += [f"{e.max():.4e}", f"{np.quantile(e, 0.95):.4e}", f"{np.median(e):.4e}",
                    f"{table[pick, column].mean():+.4e}"]
        row += [f"{table[pick, 5].mean():.1f}", f"{table[pick, 6].mean():.1f}",
                f"{np.abs(table[pick, 1]).max():.2e}", f"{np.abs(table[pick, 2]).max():.2e}"]
        rows.append(row)
    write("opensn_points_error.csv",
          ["rho_over_R_above", "rho_over_R_up_to", "points",
           "alpha_1.25_max_abs_rel_error", "alpha_1.25_p95", "alpha_1.25_median",
           "alpha_1.25_mean_signed",
           "alpha_1.00_max_abs_rel_error", "alpha_1.00_p95", "alpha_1.00_median",
           "alpha_1.00_mean_signed",
           "mean_rays_traced_alpha_1.25", "mean_rays_traced_alpha_1.00",
           "max_abs_opensn_over_replica_minus_1_alpha_1.25",
           "max_abs_opensn_over_replica_minus_1_alpha_1.00"], rows)


def jump():
    """The exact flux is continuous across the surface, so the jump of the numerical flux,
    relative to the flux, is the difference of the relative errors of the two rules there."""
    table = list(csv.DictReader(open(os.path.join(OUT, "pointwise_lines.csv"))))
    rows = []
    for label in ORIENTATIONS:
        at = {float(r["rho_over_R"]): r for r in table if r["orientation"] == label}
        below, above, first = at[1.2499], at[1.2501], at[1.0005]
        s125, c125 = float(below["sphere_32x64_rel_error"]), float(above["cone_16x32_rel_error"])
        s100, c100 = float(first["sphere_32x64_rel_error"]), float(first["cone_16x32_rel_error"])
        rows.append([label, f"{s125:+.4e}", f"{c125:+.4e}", f"{c125 - s125:+.4e}",
                     f"{float(above['sphere_32x64_rel_error']) - s125:+.4e}",
                     f"{s100:+.4e}", f"{c100:+.4e}", f"{c100 - s100:+.4e}"])
    write("switch_jump.csv",
          ["orientation", "rel_error_full_sphere_at_1.2499R", "rel_error_cone_at_1.2501R",
           "jump_at_1.25R_production", "change_of_the_full_sphere_error_from_1.2499R_to_1.2501R",
           "rel_error_full_sphere_at_1.0005R", "rel_error_cone_at_1.0005R",
           "jump_at_R_if_the_switch_were_at_R"], rows)


if __name__ == "__main__":
    steps = {"lines": lines, "shell": shell, "solid": solid, "opensn": opensn, "jump": jump}
    for step in sys.argv[1:]:
        steps[step]()
