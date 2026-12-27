#!/usr/bin/env python3
"""Completes a tetrahedral mesh of the earlier paper with a mesh of the cube at its source.

usage: complete_cube_mesh.py CLONE K OUTPUT.msh

CLONE is a clone of github.com/ragusa/sweep_uncollided, branch `reflected`, the code of Woodsford,
Ragusa and Morel, Prog. Nucl. Energy 200 (2026) 106524. Its folders xyz/geo_1/k_<K> hold the
meshes of the cube [0, 1]^3 without the cube [0, 0.1]^3 at the source: K = 40, 20 and 10 give
the 2,862, 17,908 and 135,017 cells of that paper.

OpenSn needs the source inside the mesh, so this script fills the hole. The faces of the stored
mesh around the hole are kept. The three squares of the hole on the planes x = 0, y = 0 and z = 0
are cut into triangles from the source to the edges of the stored mesh. Gmsh then fills this
closed surface with tetrahedra. The stored cells come first in the output (block 1), then the
cells of the hole (block 2). Needs the gmsh Python module.
"""

import os
import sys

import gmsh
import numpy as np

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "common"))
from meshes import orient, write_msh

SIDE = 0.1  # of the hole
LOCAL_FACES = np.array([[1, 2, 3], [0, 3, 2], [0, 1, 3], [0, 2, 1]])


def boundary_faces(tetrahedra):
    """Faces that belong to one tetrahedron, with their outward orientation."""
    faces = tetrahedra[:, LOCAL_FACES].reshape(-1, 3)
    _, index, counts = np.unique(np.sort(faces, axis=1), axis=0, return_index=True,
                                 return_counts=True)
    assert counts.max() <= 2, "a face belongs to more than two cells"
    return faces[index[counts == 1]]


def fill_hole(nodes, hole_faces):
    """New nodes and tetrahedra of the hole; the cells index the nodes followed by the new."""
    origin = len(nodes)
    points = np.vstack([nodes, [[0.0, 0.0, 0.0]]])
    # An edge that belongs to one face of the hole lies on a coordinate plane.
    edges = np.sort(hole_faces[:, [[0, 1], [1, 2], [2, 0]]].reshape(-1, 2), axis=1)
    unique, counts = np.unique(edges, axis=0, return_counts=True)
    rim = unique[counts == 1]
    fans = []
    for axis in range(3):
        on_plane = rim[np.all(points[rim][:, :, axis] == 0.0, axis=1)]
        area = 0.5 * np.linalg.norm(np.cross(points[on_plane[:, 0]], points[on_plane[:, 1]]),
                                    axis=1)
        assert abs(area.sum() - SIDE**2) < 1.0e-10 * SIDE**2, "the triangles miss the square"
        fans.append(np.column_stack([np.full(len(on_plane), origin), on_plane]))
    surface = np.vstack([hole_faces] + fans)
    used = np.unique(surface)
    tag = np.zeros(len(points), dtype=np.int64)
    tag[used] = np.arange(1, len(used) + 1)

    gmsh.initialize()
    gmsh.option.setNumber("General.Terminal", 0)
    entity = gmsh.model.addDiscreteEntity(2)
    gmsh.model.mesh.addNodes(2, entity, tag[used].tolist(), points[used].ravel().tolist())
    gmsh.model.mesh.addElementsByType(entity, 2, [], tag[surface].ravel().tolist())
    gmsh.model.geo.addVolume([gmsh.model.geo.addSurfaceLoop([entity])])
    gmsh.model.geo.synchronize()
    gmsh.model.mesh.generate(3)
    tags, coordinates, _ = gmsh.model.mesh.getNodes()
    _, cells = gmsh.model.mesh.getElementsByType(4)
    gmsh.finalize()

    tags, coordinates = tags.astype(np.int64), coordinates.reshape(-1, 3)
    new = tags > len(used)
    index = np.full(tags.max() + 1, -1, dtype=np.int64)
    index[tags[~new]] = used[tags[~new] - 1]
    assert np.array_equal(coordinates[~new], points[index[tags[~new]]]), "the surface changed"
    index[tags[new]] = len(points) + np.arange(new.sum())
    return np.vstack([points[-1:], coordinates[new]]), index[cells.astype(np.int64)].reshape(-1, 4)


def main():
    clone, k, out = sys.argv[1:4]
    stored = os.path.join(clone, "xyz", "geo_1", f"k_{k}")
    nodes = np.loadtxt(os.path.join(stored, "pt2xyz.txt"))
    bulk, bulk_volume = orient(nodes, np.loadtxt(os.path.join(stored, "el2pt.txt"),
                                                 dtype=np.int64))
    outer = boundary_faces(bulk)
    hole = outer[np.all(nodes[outer] <= SIDE, axis=(1, 2))][:, ::-1]
    new_nodes, near = fill_hole(nodes, hole)
    nodes = np.vstack([nodes, new_nodes])
    near, near_volume = orient(nodes, near)
    tetrahedra = np.vstack([bulk, near])

    outer = nodes[boundary_faces(tetrahedra)]
    assert np.all(np.any(np.all(outer == 0.0, axis=1) | np.all(outer == 1.0, axis=1), axis=1)), \
        "the mesh has a boundary face inside the cube"
    # The stored coordinates are rounded to six decimals.
    assert abs(bulk_volume.sum() + near_volume.sum() - 1.0) < 1.0e-5
    write_msh(out, nodes, tetrahedra, [1] * len(bulk) + [2] * len(near))
    print(f"{len(bulk)} stored cells and {len(near)} cells in the hole")


if __name__ == "__main__":
    main()
