"""Geometry, materials and exact uncollided flux of the target-chamber problem.

A spherical vacuum chamber with a point source at its center, a metal wall, a shield and
air outside, crossed by cylindrical ports whose axes pass through the center:

    r < 500 cm            chamber, vacuum                      block 1
    500 < r < 510 cm      wall                                 block 2
    510 < r < 550 cm      shield                               block 3
    550 < r < 800 cm      air                                  block 4
    ports                 vacuum through the wall and shield   block 1

48 ports of radius 25 cm lie on eight cones (polar angles 23.5, 30, 44.5 and 50 degrees
from each pole, 4, 4, 8 and 8 ports) and 4 ports of radius 40 cm on the equator. The
arrangement is symmetric about the three coordinate planes, so the uncollided flux in the
octant x, y, z > 0 is that of the whole chamber: no path from the center crosses the planes.
The mesh covers that octant, with the source at its corner and vacuum boundaries, and holds
four whole ports and five ports cut in half by a coordinate plane.

A straight path from the center stays in a port until its distance to the port axis exceeds
the port radius, at the radius r* = (port radius) / sin(angle to the axis); after that it
is in the wall or the shield. Ports do not overlap, so at most one port matters for a path.
The exact flux uses the spheres and cylinders themselves, not their faceted mesh.
"""

import numpy as np

R_CHAMBER, R_WALL, R_SHIELD, R_AIR = 500.0, 510.0, 550.0, 800.0
SIGMA_T = {1: 0.0, 2: 0.10, 3: 0.12, 4: 1.0e-4}  # 1/cm, by block
SOURCE_STRENGTH = 1.0
BEAM_PORT_RADIUS, EQUATOR_PORT_RADIUS = 25.0, 40.0


def ports():
    """Unit axes [52, 3] and radii [52] of the ports."""
    axes, radii = [], []
    cones = [(23.5, 4, 45.0), (30.0, 4, 0.0), (44.5, 8, 22.5), (50.0, 8, 0.0)]
    for polar, count, first in cones:
        for pole in (polar, 180.0 - polar):
            for k in range(count):
                theta, phi = np.radians(pole), np.radians(first + 360.0 * k / count)
                axes.append([np.sin(theta) * np.cos(phi), np.sin(theta) * np.sin(phi),
                             np.cos(theta)])
                radii.append(BEAM_PORT_RADIUS)
    for phi in (45.0, 135.0, 225.0, 315.0):
        axes.append([np.cos(np.radians(phi)), np.sin(np.radians(phi)), 0.0])
        radii.append(EQUATOR_PORT_RADIUS)
    return np.array(axes), np.array(radii)


def port_exit_radius(directions):
    """Radius at which the path along each unit direction leaves its port (0 if in none), for
    directions in the octant x, y, z >= 0."""
    axes, radii = ports()
    in_octant = axes.min(axis=1) > -1.0e-12
    axes, radii = axes[in_octant], radii[in_octant]
    cosine = directions @ axes.T
    sine = np.sqrt(np.maximum(0.0, 1.0 - cosine**2))
    with np.errstate(divide="ignore"):
        exit_radius = np.where(cosine > 0.0, radii / sine, 0.0)
    return exit_radius.max(axis=1)


def optical_depth(points):
    """Optical depth from the center to points [n, 3]."""
    radius = np.linalg.norm(points, axis=1)
    # The path is in vacuum up to r_void: the chamber, then a port if it is in one.
    in_port = np.clip(port_exit_radius(points / radius[:, None]), R_CHAMBER, R_SHIELD)

    def overlap(inner, outer):
        return np.maximum(0.0, np.minimum(radius, outer) - np.maximum(in_port, inner))

    return (SIGMA_T[2] * overlap(R_CHAMBER, R_WALL) + SIGMA_T[3] * overlap(R_WALL, R_SHIELD)
            + SIGMA_T[4] * np.maximum(0.0, radius - R_SHIELD))


def exact_flux(points):
    """Exact uncollided scalar flux at points [n, 3] away from the center."""
    radius = np.linalg.norm(points, axis=1)
    return SOURCE_STRENGTH * np.exp(-optical_depth(points)) / (4.0 * np.pi * radius**2)


def direction(polar, azimuth):
    """Unit vector of polar angle and azimuth in degrees."""
    theta, phi = np.radians(polar), np.radians(azimuth)
    return np.array([np.sin(theta) * np.cos(phi), np.sin(theta) * np.sin(phi), np.cos(theta)])


def line_points():
    """Points of the lines of the figures: name -> (abscissa [m], points [m, 3]).

    "port": the axis of the first port (polar angle 23.5 degrees, azimuth 45 degrees), from
    r = 20 to 790 cm; "shield": a radius away from every port (70 and 65 degrees); "arc": an
    arc of radius 650 cm across the beam of the first port, whose abscissa is the angle to
    the port axis in degrees.
    """
    radius = 20.0 + 2.0 * np.arange(386)
    angle = -12.0 + 0.1 * np.arange(241)
    return {
        "port": (radius, radius[:, None] * direction(23.5, 45.0)),
        "shield": (radius, radius[:, None] * direction(70.0, 65.0)),
        "arc": (angle, 650.0 * np.array([direction(23.5 + a, 45.0) for a in angle])),
    }


def cut_cells(nodes):
    """True for the tetrahedra [cells, 4, 3] that the edge of a beam cuts: the rays from the
    source to their nodes do not all leave their port at the same radius, limited to the wall and
    the shield."""
    length = np.maximum(np.linalg.norm(nodes, axis=2, keepdims=True), 1.0e-300)
    leave = port_exit_radius((nodes / length).reshape(-1, 3)).reshape(-1, 4)
    beyond_wall = length.max(axis=(1, 2)) > R_CHAMBER
    return beyond_wall & (np.ptp(np.clip(leave, R_CHAMBER, R_SHIELD), axis=1) > 1.0e-9)
