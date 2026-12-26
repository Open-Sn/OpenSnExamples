#!/usr/bin/env python3
"""Meshes one octant of the target chamber of target_chamber.py with Gmsh.

usage: make_target_chamber_mesh.py H [--port-size P] [--out FILE]

H is the cell size (cm) in the wall, the shield and the ports. In the air the size grows
linearly from H at r = 570 cm to 3 H at the outer boundary. In the chamber it grows from H at
r = 480 cm towards the centre, up to 4 H, but stays below 0.15 r so that the flux, which
varies as 1 / r^2, changes by a similar fraction across every cell; it is not smaller than
H / 4. Blocks: 1 chamber and ports, 2 wall, 3 shield, 4 air. The surfaces are meshed with
flat triangles, so the mesh approximates the spheres and cylinders.

--port-size P refines the mesh around the ports and along the edge of the beam of each port,
where the flux falls by a factor of several hundred across a few centimetres. A ray from the
source at the angle g to the axis of a port of radius rho leaves the port at the radius
rho / sin(g): it stays in the port through the wall and the shield when sin(g) < rho / 550,
and crosses all of both when sin(g) > rho / 500. Beyond the shield the edge of the beam is
therefore near the cone at the distance rho t / 525 from the axis, t being the coordinate
along the axis, and it is 1.8e-4 rho t wide (2.5 to 5.8 cm). The cell size is P within 3 cm
of that cone, and of the cylinder of the port for t < 525 cm, and grows by 0.3 cm per cm
away from it; it applies for t > 470 cm. The file is then target_chamber_h<H>p<P>.msh.

Needs the gmsh Python module (see README.md).
"""

import argparse
import os

import gmsh
import numpy as np

import target_chamber as tc

HERE = os.path.dirname(os.path.abspath(__file__))
REPO = os.path.dirname(HERE)


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("h", type=float)
    parser.add_argument("--port-size", type=float)
    parser.add_argument("--out")
    args = parser.parse_args()
    name = f"target_chamber_h{args.h:g}" + (f"p{args.port_size:g}" if args.port_size else "")
    out = args.out or os.path.join(REPO, "meshes", name + ".msh")
    os.makedirs(os.path.dirname(out), exist_ok=True)

    gmsh.initialize()
    gmsh.option.setNumber("General.Terminal", 0)
    gmsh.model.add("target_chamber")
    occ = gmsh.model.occ

    def octant(shape):
        box = occ.addBox(0.0, 0.0, 0.0, tc.R_AIR + 10.0, tc.R_AIR + 10.0, tc.R_AIR + 10.0)
        return occ.intersect([shape], [(3, box)])[0]

    spheres = []
    for radius in (tc.R_CHAMBER, tc.R_WALL, tc.R_SHIELD, tc.R_AIR):
        spheres += octant((3, occ.addSphere(0.0, 0.0, 0.0, radius)))
    axes, radii = tc.ports()
    # The cylinders extend 20 cm beyond the wall and the shield on both sides.
    inner, outer = tc.R_CHAMBER - 20.0, tc.R_SHIELD + 20.0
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
            large = {tc.R_CHAMBER: 1, tc.R_WALL: 2, tc.R_SHIELD: 3, tc.R_AIR: 4}
            block = next(b for r, b in large.items() if abs(extent - r) < 1.0)
        else:  # a piece of a port cylinder
            block = 1 if centre < tc.R_SHIELD else 4
        blocks[block].append(tag)
    for block, tags in blocks.items():
        gmsh.model.addPhysicalGroup(3, tags, block)
    volume = {block: sum(occ.getMass(3, tag) for tag in tags) for block, tags in blocks.items()}

    def positive(a):
        return f"(({a})+Fabs({a}))/2"

    def smaller(a, b):
        return f"((({a})+({b})-Fabs(({a})-({b})))/2)"

    def larger(a, b):
        return f"((({a})+({b})+Fabs(({a})-({b})))/2)"

    r = "Sqrt(x*x+y*y+z*z)"
    inward = positive(f"{tc.R_CHAMBER - 20.0}-{r}") + "/100"
    outward = positive(f"{r}-{tc.R_SHIELD + 20.0}") + "/230"
    near_wall = f"{args.h}*(1+{inward}+2*{outward})"
    near_source = larger(f"0.15*{r}", f"{args.h / 4.0}")
    size = smaller(near_wall, near_source)
    if args.port_size:
        middle = 0.5 * (tc.R_CHAMBER + tc.R_SHIELD)
        for axis, radius in in_octant:
            a = [float(value) for value in axis]
            t = f"({a[0]!r}*x+{a[1]!r}*y+{a[2]!r}*z)"
            from_axis = f"Sqrt({positive(f'x*x+y*y+z*z-{t}*{t}')})"
            edge = f"{float(radius) / middle!r}*{larger(t, repr(middle))}"
            away = positive(f"Fabs({from_axis}-{edge})-3") + "+" + positive(f"470-{t}")
            size = smaller(size, f"{args.port_size}+0.3*({away})")
    field = gmsh.model.mesh.field.add("MathEval")
    gmsh.model.mesh.field.setString(field, "F", size)
    gmsh.model.mesh.field.setAsBackgroundMesh(field)
    gmsh.option.setNumber("Mesh.MeshSizeExtendFromBoundary", 0)
    gmsh.option.setNumber("Mesh.MeshSizeFromPoints", 0)
    gmsh.option.setNumber("Mesh.MeshSizeFromCurvature", 0)
    gmsh.option.setNumber("Mesh.MeshSizeMax", 4.0 * args.h)
    gmsh.option.setNumber("Mesh.Algorithm3D", 10)  # HXT Delaunay
    gmsh.option.setNumber("General.NumThreads", 1)  # one thread: the same mesh every time
    gmsh.model.mesh.generate(3)

    counts = {}
    for block, tags in blocks.items():
        counts[block] = sum(len(gmsh.model.mesh.getElementsByType(4, tag)[0]) for tag in tags)
    gmsh.option.setNumber("Mesh.MshFileVersion", 4.1)
    gmsh.option.setNumber("Mesh.Binary", 1)
    gmsh.write(out)
    version = gmsh.option.getString("General.Version")
    gmsh.finalize()
    print(f"wrote {out}: {sum(counts.values())} tetrahedra (chamber and ports {counts[1]}, "
          f"wall {counts[2]}, shield {counts[3]}, air {counts[4]}), Gmsh {version}")
    print("volumes of the blocks (cm^3):", {b: round(v) for b, v in volume.items()})


if __name__ == "__main__":
    main()
