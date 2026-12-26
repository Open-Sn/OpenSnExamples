#!/usr/bin/env python3
"""See-through pictures of the material hull, from the hull files of export_vtk.py.

usage: make_hull_figures.py [dogleg] [chamber] [unfolded] [chamber_whole] [chamber_port]
                             [--dogleg-mesh T2] [--chamber-mesh h7]

Reads vtk/dogleg_hull_<mesh>.vtk and vtk/chamber_hull_<mesh>.vtk (not tracked; written by
`export_vtk.py dogleg` and `export_vtk.py chamber --mesh <mesh>`, which rebuild the hull from
the cells of a flux file and check its size against the log of the run) and writes
figures/dogleg_hull_<mesh>_seethrough.png, figures/dogleg_hull_<mesh>_unfolded.png and
figures/chamber_hull_<mesh>_{seethrough,whole,port}.png. No run of OpenSn is needed. The mesh
names are those of the campaign.

The unfolded hull is that of Kobayashi problem 3, whose planes x = 0, y = 0 and z = 0 reflect.
It is built here as UncollidedProblem::BuildMaterialHull builds it at OpenSn 49d968252: the
hull mirrored across every combination of the reflecting planes, without the triangles that
lie on them. For the mesh T3 this gives the 91,104 triangles that OpenSn reports.

The faces are drawn with transparency, from the farthest to the nearest, so that the
interfaces inside the domain are seen through its boundary. The colors are those of the
pictures of visit_figures.py: the source region blue, the duct and the ports orange.
"""

import argparse
import os
import re

import numpy as np

import style

import matplotlib.pyplot as plt  # noqa: E402  (style selects the backend)
from matplotlib.colors import to_rgb  # noqa: E402
from mpl_toolkits.mplot3d.art3d import Poly3DCollection  # noqa: E402

HERE = os.path.dirname(os.path.abspath(__file__))
REPO = os.path.dirname(HERE)
VTK = os.path.join(REPO, "vtk")
FIGURES = os.path.join(REPO, "figures")


def read_hull(path):
    """Points [n, 3], faces [f, 3] and the cell data of a hull file (legacy VTK, binary)."""
    data = open(path, "rb").read()
    match = re.search(rb"POINTS (\d+) double\n", data)
    count = int(match.group(1))
    points = np.frombuffer(data, ">f8", 3 * count, match.end()).reshape(count, 3)
    match = re.search(rb"POLYGONS (\d+) (\d+)\n", data)
    faces, size = int(match.group(1)), int(match.group(2))
    connectivity = np.frombuffer(data, ">i4", size, match.end()).reshape(faces, size // faces)
    if not np.all(connectivity[:, 0] == 3):
        raise RuntimeError(f"{path}: the faces are not all triangles")
    fields = {}
    for match in re.finditer(rb"SCALARS (\w+) double 1\nLOOKUP_TABLE default\n", data):
        fields[match.group(1).decode()] = np.frombuffer(data, ">f8", faces, match.end())
    return points, connectivity[:, 1:], fields


def render(points, faces, layers, view, box, name, width, dpi=250, shade=0.0, zoom=1.0,
           fade=None):
    """Draws the layers (mask, color, opacity, edge opacity, edge width) and crops the image.

    With shade > 0 a face is darkened by up to that fraction as it turns away from the viewer,
    which gives a curved surface its relief. zoom enlarges the drawing in its frame. fade, one
    factor per face, multiplies the opacity of the faces and of their edges.
    """
    figure = plt.figure(figsize=(width, width), dpi=dpi)
    axis = figure.add_subplot(projection="3d", proj_type="ortho")
    triangles = points[faces]
    selected = np.zeros(len(faces), dtype=bool)
    face_colors = np.zeros((len(faces), 4))
    edge_colors = np.zeros((len(faces), 4))
    widths = np.zeros(len(faces))
    for mask, color, opacity, edge_opacity, edge_width in layers:
        rgb = np.array(to_rgb(color))
        selected |= mask
        face_colors[mask] = (*rgb, opacity)
        edge_colors[mask] = (*(0.6 * rgb), edge_opacity)
        widths[mask] = edge_width
    if shade > 0.0:
        elevation, azimuth = np.radians(view)
        toward = np.array([np.cos(elevation) * np.cos(azimuth),
                           np.cos(elevation) * np.sin(azimuth), np.sin(elevation)])
        normal = np.cross(triangles[:, 1] - triangles[:, 0], triangles[:, 2] - triangles[:, 0])
        normal /= np.linalg.norm(normal, axis=1)[:, None]
        face_colors[:, :3] *= (1.0 - shade * (1.0 - np.abs(normal @ toward)))[:, None]
    if fade is not None:
        face_colors[:, 3] *= fade
        edge_colors[:, 3] *= fade
    # One collection for all the layers, so that the faces are sorted together by depth.
    axis.add_collection3d(Poly3DCollection(
        triangles[selected], facecolors=face_colors[selected],
        edgecolors=edge_colors[selected], linewidths=widths[selected]))
    low, high = np.asarray(box[0], float), np.asarray(box[1], float)
    axis.set_xlim(low[0], high[0])
    axis.set_ylim(low[1], high[1])
    axis.set_zlim(low[2], high[2])
    axis.set_box_aspect(high - low, zoom=zoom)
    axis.view_init(elev=view[0], azim=view[1])
    axis.set_axis_off()
    figure.subplots_adjust(0, 0, 1, 1)
    figure.canvas.draw()
    image = np.asarray(figure.canvas.buffer_rgba()).copy()
    plt.close(figure)
    # Crop the white margin that the 3D axes leave around the drawing.
    ink = np.any(image[:, :, :3] < 250, axis=2)
    rows, columns = np.where(ink.any(axis=1))[0], np.where(ink.any(axis=0))[0]
    pad = dpi // 20
    image = image[max(rows[0] - pad, 0):rows[-1] + pad, max(columns[0] - pad, 0):columns[-1] + pad]
    path = os.path.join(FIGURES, name + ".png")
    plt.imsave(path, image, dpi=dpi)
    print("wrote", os.path.relpath(path, REPO), f"({int(selected.sum()):,} faces)")


def dogleg(mesh):
    """Boundary of the domain as a faint mesh, duct and source region seen through it."""
    points, faces, fields = read_hull(os.path.join(VTK, f"dogleg_hull_{mesh}.vtk"))
    kind = fields["kind"]
    layers = [(kind == 0, style.AXIS, 0.04, 0.30, 0.25),
              (kind == 1, style.ORANGE, 0.38, 0.70, 0.30),
              (kind == 2, style.BLUE, 0.45, 0.80, 0.30)]
    render(points, faces, layers, (24.0, -52.0), (points.min(axis=0), points.max(axis=0)),
           f"dogleg_hull_{mesh}_seethrough", style.ONE_AND_HALF)


def unfold(points, faces, fields, keep=None):
    """The hull mirrored across x = 0, y = 0 and z = 0, without the faces on these planes.

    Returns the points, the faces, their kind and the number of the copy (0 is the hull
    itself). By default the faces kept are those that are not on the three planes, where the
    field `plane` of a dog-leg hull is 1, 3 and 5.
    """
    if keep is None:
        keep = ~np.isin(fields["plane"], (1.0, 3.0, 5.0))
    copies = [np.array([sx, sy, sz]) for sz in (1.0, -1.0) for sy in (1.0, -1.0)
              for sx in (1.0, -1.0)]
    all_points = np.concatenate([points * sign for sign in copies])
    all_faces = np.concatenate([faces[keep] + c * len(points) for c in range(len(copies))])
    kind = np.tile(fields["kind"][keep], len(copies))
    copy = np.repeat(np.arange(len(copies)), int(keep.sum()))
    return all_points, all_faces, kind, copy


def unfolded(mesh):
    """The hull of the meshed octant and its seven mirror images, for the image sources."""
    points, faces, fields = read_hull(os.path.join(VTK, f"dogleg_hull_{mesh}.vtk"))
    points, faces, kind, copy = unfold(points, faces, fields)
    print(f"unfolded hull of {mesh}: {len(faces):,} triangles from {len(fields['kind']):,}")
    own = copy == 0
    # The boundary is drawn alike in all the copies; the interfaces of the hull itself are
    # drawn in full colors and those of its images in light ones.
    layers = [(kind == 0, style.AXIS, 0.02, 0.16, 0.20),
              ((kind == 1) & ~own, style.ORANGE_RAMP[0], 0.28, 0.30, 0.15),
              ((kind == 2) & ~own, style.BLUE, 0.16, 0.25, 0.15),
              ((kind == 1) & own, style.ORANGE, 0.80, 0.90, 0.30),
              ((kind == 2) & own, style.BLUE, 0.80, 0.90, 0.30)]
    # Seen from the side of the meshed octant, x, y, z > 0.
    render(points, faces, layers, (24.0, 34.0), (points.min(axis=0), points.max(axis=0)),
           f"dogleg_hull_{mesh}_unfolded", style.ONE_AND_HALF)


def chamber(mesh):
    """Wall, shield and ports of the chamber seen from outside, through the shield."""
    points, faces, fields = read_hull(os.path.join(VTK, f"chamber_hull_{mesh}.vtk"))
    kind = fields["kind"]
    # 21: chamber or port against the wall, 32: wall against the shield, 31: port against the
    # shield, 41: mouth of a port in the air, 43: outside of the shield. The boundary of the
    # domain (0), three planes of symmetry and the outer faces of the air, is not drawn.
    layers = [(kind == 21, style.BLUE, 0.30, 0.0, 0.0),
              (kind == 32, style.AXIS, 0.12, 0.0, 0.0),
              (kind == 31, style.ORANGE, 0.60, 0.0, 0.0),
              (kind == 41, style.ORANGE_RAMP[2], 0.75, 0.0, 0.0),
              (kind == 43, style.AXIS, 0.16, 0.0, 0.0)]
    drawn = np.isin(kind, (21, 31, 32, 41, 43))
    used = points[np.unique(faces[drawn])]
    render(points, faces, layers, (24.0, 32.0), (used.min(axis=0), used.max(axis=0)),
           f"chamber_hull_{mesh}_seethrough", style.ONE_AND_HALF, shade=0.45)


def chamber_whole(mesh):
    """The whole chamber: the interfaces of the meshed octant and their seven mirror images.

    An illustration of the geometry only. The planes of the octant are vacuum boundaries in
    the calculations (the source is at their common point), so OpenSn does not unfold this
    hull.
    """
    points, faces, fields = read_hull(os.path.join(VTK, f"chamber_hull_{mesh}.vtk"))
    # As in chamber(), without the face between the wall and the shield (32).
    drawn = np.isin(fields["kind"], (21, 31, 41, 43))
    points, faces, kind, copy = unfold(points, faces, fields, keep=drawn)
    layers = [(kind == 21, style.BLUE, 0.30, 0.0, 0.0),
              (kind == 31, style.ORANGE, 0.60, 0.0, 0.0),
              (kind == 41, style.ORANGE_RAMP[2], 0.80, 0.0, 0.0),
              (kind == 43, style.AXIS, 0.22, 0.0, 0.0)]
    used = points[np.unique(faces)]
    render(points, faces, layers, (24.0, 32.0), (used.min(axis=0), used.max(axis=0)),
           f"chamber_hull_{mesh}_whole", style.ONE_AND_HALF, shade=0.45, zoom=1.45)


def chamber_port(mesh, full=5.5, end=8.0):
    """Close-up of one whole port of the chamber, with the edges of the triangles of the hull.

    The port is the whole one whose axis is farthest from the three planes of the octant. The
    faces are drawn within `end` degrees of its axis, as seen from the center of the chamber;
    their opacity decreases from `full` degrees to `end`, which gives the patch a round outline.
    """
    points, faces, fields = read_hull(os.path.join(VTK, f"chamber_hull_{mesh}.vtk"))
    kind = fields["kind"]
    direction = points[faces].mean(axis=1)
    direction /= np.linalg.norm(direction, axis=1)[:, None]
    # Axis of the port: from the faces of its mouth in the air (41).
    mouth = direction[kind == 41]
    seed = mouth[np.argmax(mouth.min(axis=1))]
    axis = mouth[mouth @ seed > np.cos(np.radians(6.0))].mean(axis=0)
    axis /= np.linalg.norm(axis)
    angle = np.degrees(np.arccos(np.clip(direction @ axis, -1.0, 1.0)))
    near = angle < end
    fade = np.clip((end - angle) / (end - full), 0.0, 1.0)
    print(f"port of {mesh}: axis ({axis[0]:.3f}, {axis[1]:.3f}, {axis[2]:.3f}), "
          f"{int((near & np.isin(kind, (21, 31, 41, 43))).sum()):,} faces")
    # As in chamber(), without the face between the wall and the shield (32).
    layers = [((kind == 21) & near, style.BLUE, 0.42, 0.75, 0.22),
              ((kind == 31) & near, style.ORANGE, 0.65, 0.85, 0.22),
              ((kind == 41) & near, style.ORANGE_RAMP[2], 0.80, 0.85, 0.22),
              ((kind == 43) & near, style.AXIS, 0.16, 0.60, 0.20)]
    drawn = near & np.isin(kind, (21, 31, 41, 43))
    used = points[np.unique(faces[drawn])]
    render(points, faces, layers, (20.0, 18.0), (used.min(axis=0), used.max(axis=0)),
           f"chamber_hull_{mesh}_port", style.SINGLE, dpi=300, shade=0.35, fade=fade)


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("figures", nargs="*",
                        default=["dogleg", "chamber", "unfolded", "chamber_whole", "chamber_port"])
    parser.add_argument("--dogleg-mesh", default="T2")
    parser.add_argument("--chamber-mesh", default="h7")
    args = parser.parse_args()
    os.makedirs(FIGURES, exist_ok=True)
    if "dogleg" in args.figures:
        dogleg(args.dogleg_mesh)
    if "chamber" in args.figures:
        chamber(args.chamber_mesh)
    if "unfolded" in args.figures:
        unfolded(args.dogleg_mesh)
    if "chamber_whole" in args.figures:
        chamber_whole(args.chamber_mesh)
    if "chamber_port" in args.figures:
        chamber_port(args.chamber_mesh)


if __name__ == "__main__":
    main()
