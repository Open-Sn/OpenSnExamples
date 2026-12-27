"""Dog-leg duct of Kobayashi problem 3 with a point source: geometry and exact uncollided flux.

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
# The four boxes of the dog-leg duct, (lower corner, upper corner), in cm.
DUCT = [
    ((0.0, 10.0, 0.0), (10.0, 50.0, 10.0)),
    ((0.0, 50.0, 0.0), (30.0, 60.0, 10.0)),
    ((30.0, 50.0, 0.0), (40.0, 60.0, 30.0)),
    ((30.0, 50.0, 30.0), (40.0, 100.0, 40.0)),
]
SOURCE_REGION = ((0.0, 0.0, 0.0), (10.0, 10.0, 10.0))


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
    """Optical depth from the origin to points [n, 3]."""
    radius = np.linalg.norm(points, axis=1)
    in_duct = sum(length_in_box(points, lower, upper) for lower, upper in DUCT)
    return SIGMA_SHIELD * radius - (SIGMA_SHIELD - SIGMA_DUCT) * in_duct


def exact_flux(points):
    """Exact uncollided scalar flux at points [n, 3] away from the origin."""
    radius = np.linalg.norm(points, axis=1)
    return SOURCE_STRENGTH * np.exp(-optical_depth(points)) / (4.0 * np.pi * radius**2)


def inside(points, box):
    return np.all((points >= box[0]) & (points <= box[1]), axis=1)


def regions(centroids):
    """Region index of each cell from its centroid: 0 source region, 1 duct, 2 shield."""
    region = np.full(len(centroids), 2, dtype=int)
    for box in DUCT:
        region[inside(centroids, box)] = 1
    region[inside(centroids, SOURCE_REGION)] = 0
    return region
