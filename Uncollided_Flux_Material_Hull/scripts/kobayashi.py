"""Modified Kobayashi dog-leg problem: geometry, exact uncollided flux and error norms.

One eighth of Kobayashi problem 3, 60 x 100 x 60 cm, with a point source of strength 1000
at the origin. Total cross sections: 0.1 /cm in the source region and the shield, 1e-4 /cm
in the duct. The exact uncollided scalar flux is

    phi(x) = S exp(-tau(x)) / (4 pi |x|^2),

with the optical depth tau computed from the benchmark boxes, not from a mesh: the straight
path from the origin to x is clipped against the four boxes of the duct.
"""

import numpy as np

SOURCE_STRENGTH = 1000.0
SIGMA_SHIELD = 0.1
SIGMA_DUCT = 1.0e-4
DOMAIN = ((0.0, 0.0, 0.0), (60.0, 100.0, 60.0))
# The four boxes of the dog-leg duct, (lower corner, upper corner), in cm.
DUCT = [
    ((0.0, 10.0, 0.0), (10.0, 50.0, 10.0)),
    ((0.0, 50.0, 0.0), (30.0, 60.0, 10.0)),
    ((30.0, 50.0, 0.0), (40.0, 60.0, 30.0)),
    ((30.0, 50.0, 30.0), (40.0, 100.0, 40.0)),
]
SOURCE_REGION = ((0.0, 0.0, 0.0), (10.0, 10.0, 10.0))
# Centerline of the duct: straight legs between these points, 150 cm in all.
CENTERLINE = [(5.0, 5.0, 5.0), (5.0, 55.0, 5.0), (35.0, 55.0, 5.0), (35.0, 55.0, 35.0),
              (35.0, 95.0, 35.0)]
# Path length at which the centerline leaves the source region.
CENTERLINE_SOURCE_REGION_END = 5.0

# Quadrature of degree 4 on the unit tetrahedron (Xiao and Gimbutas 2010), Table A.2 of
# Woodsford, Ragusa and Morel (2026): x, y, z, weight. The weights sum to 1/6.
TET_RULE = np.array([
    [9.720464e-02, 1.066042e-01, 6.843904e-01, 1.774467e-02],
    [2.956950e-02, 3.292330e-01, 3.179036e-01, 1.837237e-02],
    [4.327102e-01, 1.038441e-01, 3.538232e-01, 2.582935e-02],
    [2.402767e-01, 3.044484e-01, 1.268017e-01, 3.223514e-02],
    [1.294114e-01, 5.380072e-01, 3.301904e-01, 1.269379e-02],
    [1.215415e-01, 8.991260e-03, 3.064940e-01, 1.323778e-02],
    [4.507659e-01, 4.329535e-01, 5.945662e-02, 1.157833e-02],
    [4.192663e-01, 5.334124e-02, 4.778144e-02, 9.988864e-03],
    [6.722329e-02, 7.412289e-01, 3.518393e-02, 9.232210e-03],
    [7.525085e-01, 8.140492e-02, 6.809937e-02, 9.212228e-03],
    [4.049051e-02, 1.746941e-01, 1.356070e-02, 6.541848e-03],
])


def length_in_box(points, lower, upper):
    """Length of the straight path from the origin to each point that lies in a box."""
    enter = np.zeros(len(points))
    leave = np.ones(len(points))
    for axis in range(3):
        x = points[:, axis]
        with np.errstate(divide="ignore", invalid="ignore"):
            t0 = np.where(x != 0.0, lower[axis] / x, np.where(lower[axis] <= 0.0, -np.inf, np.inf))
            t1 = np.where(x != 0.0, upper[axis] / x, np.where(upper[axis] >= 0.0, np.inf, -np.inf))
        enter = np.maximum(enter, np.minimum(t0, t1))
        leave = np.minimum(leave, np.maximum(t0, t1))
    return np.maximum(0.0, leave - enter) * np.linalg.norm(points, axis=1)


def optical_depth(points):
    """Optical depth of the one-group problem from the origin to points [n, 3]."""
    radius = np.linalg.norm(points, axis=1)
    in_duct = sum(length_in_box(points, lower, upper) for lower, upper in DUCT)
    return SIGMA_SHIELD * radius - (SIGMA_SHIELD - SIGMA_DUCT) * in_duct


def exact_flux(points, factor=1.0):
    """Exact uncollided scalar flux at points [n, 3] away from the origin.

    factor multiplies every total cross section (a group of the multigroup problem).
    """
    radius = np.linalg.norm(points, axis=1)
    return SOURCE_STRENGTH * np.exp(-factor * optical_depth(points)) / (4.0 * np.pi * radius**2)


def inside(points, box, tolerance=0.0):
    lower, upper = np.array(box[0]) - tolerance, np.array(box[1]) + tolerance
    return np.all((points >= lower) & (points <= upper), axis=1)


def regions(centroids):
    """Region index of each cell from its centroid: 0 source region, 1 duct, 2 shield."""
    region = np.full(len(centroids), 2, dtype=int)
    for box in DUCT:
        region[inside(centroids, box)] = 1
    region[inside(centroids, SOURCE_REGION)] = 0
    return region


def tet_error_terms(nodes, phi):
    """Squared L2 error and squared L2 norm of the exact flux on each tetrahedron.

    nodes is [cell, 4, 3] and phi [cell, 4]. The numerical flux is linear on a tetrahedron,
    so it is evaluated exactly at the points of the degree-4 rule; the exact flux is sampled
    there.
    """
    edges = nodes[:, 1:, :] - nodes[:, :1, :]
    volume6 = np.abs(np.linalg.det(edges))
    squared_error = np.zeros(len(nodes))
    squared_norm = np.zeros(len(nodes))
    for x, y, z, weight in TET_RULE:
        barycentric = np.array([1.0 - x - y - z, x, y, z])
        points = np.einsum("i,cid->cd", barycentric, nodes)
        exact = exact_flux(points)
        squared_error += weight * volume6 * (phi @ barycentric - exact) ** 2
        squared_norm += weight * volume6 * exact**2
    return squared_error, squared_norm, volume6 / 6.0


# Kobayashi problem 3, case ii (50% scattering): fractional standard deviation, in percent,
# of the Monte Carlo (GMVP) reference total flux at the benchmark points, from Table 4 of
# NSC/DOC(2000)4. The 22 reference values that OpenSn's test suite stores were compared with
# the same table on 2026-11-11: all mantissas agree.
PROBLEM_3_CASE_II_FSD_PERCENT = {
    (5.0, 5.0, 5.0): 0.044, (5.0, 15.0, 5.0): 0.010, (5.0, 25.0, 5.0): 0.008,
    (5.0, 35.0, 5.0): 0.008, (5.0, 45.0, 5.0): 0.009, (5.0, 55.0, 5.0): 0.010,
    (5.0, 65.0, 5.0): 0.077, (5.0, 75.0, 5.0): 0.107, (5.0, 85.0, 5.0): 0.163,
    (5.0, 95.0, 5.0): 0.275, (15.0, 55.0, 5.0): 0.019, (25.0, 55.0, 5.0): 0.028,
    (35.0, 55.0, 5.0): 0.033, (45.0, 55.0, 5.0): 0.195, (55.0, 55.0, 5.0): 0.327,
    (5.0, 95.0, 35.0): 0.793, (15.0, 95.0, 35.0): 0.659, (25.0, 95.0, 35.0): 0.529,
    (35.0, 95.0, 35.0): 0.075, (45.0, 95.0, 35.0): 0.402, (55.0, 95.0, 35.0): 0.440,
}
