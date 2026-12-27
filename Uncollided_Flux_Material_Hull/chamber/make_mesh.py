#!/usr/bin/env python3
"""Meshes one octant of the target chamber of geometry.py.

usage: make_mesh.py H[_P] OUTPUT.msh

H is the cell size (cm) in the wall, the shield and the ports. In the air the size grows linearly
from H at r = 570 cm to 3 H at the outer boundary. In the chamber it grows from H at r = 480 cm
towards the center, up to 4 H, but stays below 0.15 r and above H / 4. Flat triangles approximate
the spheres and the cylinders. Blocks: 1 chamber and ports, 2 wall, 3 shield, 4 air.

P is the cell size along the edge of the beam of each port. A ray at the angle g to the axis of a
port of radius rho leaves the port at the radius rho / sin(g). It stays in the port through the
wall and the shield when sin(g) < rho / 550, and crosses all of both when sin(g) > rho / 500.
Beyond the shield, the edge of the beam is therefore near the cone at the distance rho t / 525
from the axis, where t is the coordinate along the axis. For t > 470 cm, the cell size is P within
3 cm of that cone and of the cylinder of the port, and grows by 0.3 cm per cm away from them.

Needs the gmsh Python module.
"""

import sys

import gmsh
import numpy as np

from geometry import R_AIR, R_CHAMBER, R_SHIELD, R_WALL, ports


def main():
    h, *port_size = [float(size) for size in sys.argv[1].split("_")]
    out = sys.argv[2]

    gmsh.initialize()
    gmsh.option.setNumber("General.Terminal", 0)
    gmsh.model.add("target_chamber")
    occ = gmsh.model.occ

    def octant(shape):
        box = occ.addBox(0.0, 0.0, 0.0, R_AIR + 10.0, R_AIR + 10.0, R_AIR + 10.0)
        return occ.intersect([shape], [(3, box)])[0]

    spheres = []
    for radius in (R_CHAMBER, R_WALL, R_SHIELD, R_AIR):
        spheres += octant((3, occ.addSphere(0.0, 0.0, 0.0, radius)))
    axes, radii = ports()
    # The cylinders extend 20 cm beyond the wall and the shield on both sides.
    inner, outer = R_CHAMBER - 20.0, R_SHIELD + 20.0
    cylinders = []
    in_octant = []
    for axis, radius in zip(axes, radii):
        if axis.min() > -1.0e-12:  # the axis is in the octant or on one of its faces
            axis = np.maximum(axis, 0.0)
            in_octant.append((axis, radius))
            cylinders += octant((3, occ.addCylinder(*(inner * axis),
                                                    *((outer - inner) * axis), radius)))
    occ.fragment(spheres, cylinders)
    occ.synchronize()

    blocks = {1: [], 2: [], 3: [], 4: []}
    for dim, tag in gmsh.model.getEntities(3):
        box = gmsh.model.getBoundingBox(dim, tag)
        extent = max(abs(value) for value in box)
        centre = np.linalg.norm(occ.getCenterOfMass(dim, tag))
        if box[3] - box[0] > 450.0:  # one of the four large pieces
            large = {R_CHAMBER: 1, R_WALL: 2, R_SHIELD: 3, R_AIR: 4}
            block = next(b for r, b in large.items() if abs(extent - r) < 1.0)
        else:  # a piece of a port cylinder
            block = 1 if centre < R_SHIELD else 4
        blocks[block].append(tag)
    for block, tags in blocks.items():
        gmsh.model.addPhysicalGroup(3, tags, block)

    def positive(a):
        return f"(({a})+Fabs({a}))/2"

    def smaller(a, b):
        return f"((({a})+({b})-Fabs(({a})-({b})))/2)"

    def larger(a, b):
        return f"((({a})+({b})+Fabs(({a})-({b})))/2)"

    r = "Sqrt(x*x+y*y+z*z)"
    inward = positive(f"{R_CHAMBER - 20.0}-{r}") + "/100"
    outward = positive(f"{r}-{R_SHIELD + 20.0}") + "/230"
    near_wall = f"{h}*(1+{inward}+2*{outward})"
    near_source = larger(f"0.15*{r}", f"{h / 4.0}")
    size = smaller(near_wall, near_source)
    if port_size:
        middle = 0.5 * (R_CHAMBER + R_SHIELD)
        for axis, radius in in_octant:
            a = [float(value) for value in axis]
            t = f"({a[0]!r}*x+{a[1]!r}*y+{a[2]!r}*z)"
            from_axis = f"Sqrt({positive(f'x*x+y*y+z*z-{t}*{t}')})"
            edge = f"{float(radius) / middle!r}*{larger(t, repr(middle))}"
            away = positive(f"Fabs({from_axis}-{edge})-3") + "+" + positive(f"470-{t}")
            size = smaller(size, f"{port_size[0]}+0.3*({away})")
    field = gmsh.model.mesh.field.add("MathEval")
    gmsh.model.mesh.field.setString(field, "F", size)
    gmsh.model.mesh.field.setAsBackgroundMesh(field)
    gmsh.option.setNumber("Mesh.MeshSizeExtendFromBoundary", 0)
    gmsh.option.setNumber("Mesh.MeshSizeFromPoints", 0)
    gmsh.option.setNumber("Mesh.MeshSizeFromCurvature", 0)
    gmsh.option.setNumber("Mesh.MeshSizeMax", 4.0 * h)
    gmsh.option.setNumber("Mesh.Algorithm3D", 10)  # HXT Delaunay
    gmsh.option.setNumber("General.NumThreads", 1)  # one thread: the same mesh every time
    gmsh.model.mesh.generate(3)

    cells, _ = gmsh.model.mesh.getElementsByType(4)
    gmsh.option.setNumber("Mesh.MshFileVersion", 4.1)
    gmsh.option.setNumber("Mesh.Binary", 1)
    gmsh.write(out)
    gmsh.finalize()
    print(f"{len(cells)} tetrahedra")


if __name__ == "__main__":
    main()
