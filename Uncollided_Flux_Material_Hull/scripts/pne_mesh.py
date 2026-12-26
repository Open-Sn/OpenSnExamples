#!/usr/bin/env python3
"""Completes a bulk-region mesh of the PNE paper with a mesh of its near-source cube.

usage: pne_mesh.py {cube,dog_leg} K [--source-repo DIR] [--out FILE]

The Python code behind Woodsford, Ragusa and Morel, Prog. Nucl. Energy 200 (2026) 106524
(repository ragusa/sweep_uncollided, branch `reflected`) stores the meshes of the paper. DIR is
a clone of that repository; without --source-repo the environment variable SWEEP_UNCOLLIDED
names it:

    cube     xyz/geo_1/k_<K>/: the cube [0, 1]^3 without the cube [0, 0.1]^3 at the source
             corner, with a cell size proportional to the distance from the source; K = 40,
             20 and 10 give the 2,862, 17,908 and 135,017 cells of the paper
    dog_leg  xyz/geo_10/k_<K>/: the Kobayashi dog-leg [0, 60] x [0, 100] x [0, 60] without
             the source cube [0, 10]^3; K = 20 and 10 give the 28,371 and 206,581 cells

That code imposes the exact flux on the faces of the hole. OpenSn needs the source inside
the mesh, so this script fills the hole:

  * the faces of the stored mesh that bound the hole are kept as they are;
  * the three squares of the hole on the planes x = 0, y = 0 and z = 0 are triangulated as
    fans from the source corner to the edges of the stored mesh;
  * Gmsh fills the closed surface with tetrahedra without changing it.

The cells of the stored mesh are written first, in their order and with their rounded
coordinates (six decimals, as that code read them); the cells of the near-source cube follow.
Blocks: for the cube, 1 for the stored cells and 2 for the near-source cube; for the dog-leg,
the blocks of the OpenSn meshes, 1 for the source cube, 2 for the duct and 3 for the shield.
The script checks that the result is conforming, that its boundary is the boundary of the
domain and that its volume is the volume of the domain.

Needs the gmsh Python module (see README.md).
"""

import argparse
import os

import gmsh
import numpy as np

import kobayashi as kb
from make_cube_mesh import write_msh

HERE = os.path.dirname(os.path.abspath(__file__))
REPO = os.path.dirname(HERE)
PROBLEMS = {  # folder of the stored mesh, side of the hole, upper corner of the domain
    "cube": ("geo_1", 0.1, (1.0, 1.0, 1.0)),
    "dog_leg": ("geo_10", 10.0, (60.0, 100.0, 60.0)),
}
LOCAL_FACES = np.array([[1, 2, 3], [0, 3, 2], [0, 1, 3], [0, 2, 1]])


def boundary_faces(tets):
    """Faces that belong to one tetrahedron, with their outward orientation."""
    faces = tets[:, LOCAL_FACES].reshape(-1, 3)
    key = np.sort(faces, axis=1)
    _, index, counts = np.unique(key, axis=0, return_index=True, return_counts=True)
    assert counts.max() <= 2, "a face belongs to more than two cells"
    return faces[index[counts == 1]]


def orient(nodes, tets):
    volume = np.linalg.det(nodes[tets[:, 1:]] - nodes[tets[:, :1]])
    tets = tets.copy()
    flip = volume < 0.0
    tets[flip, 2], tets[flip, 3] = tets[flip, 3].copy(), tets[flip, 2].copy()
    return tets, np.abs(volume) / 6.0


def fill_hole(nodes, hole_faces, side):
    """Tetrahedra of the near-source cube: new nodes and cells that index [nodes, new]."""
    origin = len(nodes)
    points = np.vstack([nodes, [[0.0, 0.0, 0.0]]])
    # Edges of the hole surface that lie on a coordinate plane belong to one hole face.
    edges = np.sort(hole_faces[:, [[0, 1], [1, 2], [2, 0]]].reshape(-1, 2), axis=1)
    unique, counts = np.unique(edges, axis=0, return_counts=True)
    rim = unique[counts == 1]
    fans = []
    for axis in range(3):
        on_plane = np.all(points[rim][:, :, axis] == 0.0, axis=1)
        fans.append(np.column_stack([np.full(on_plane.sum(), origin), rim[on_plane]]))
        area = 0.5 * np.linalg.norm(np.cross(points[fans[-1][:, 1]] - points[origin],
                                             points[fans[-1][:, 2]] - points[origin]), axis=1)
        assert abs(area.sum() - side**2) < 1.0e-10 * side**2, "the fan misses its square"
    surface = np.vstack([hole_faces] + fans)
    used = np.unique(surface)
    tag = np.zeros(len(points), dtype=np.int64)
    tag[used] = np.arange(1, len(used) + 1)

    gmsh.initialize()
    gmsh.option.setNumber("General.Terminal", 0)
    gmsh.model.add("near_source_cube")
    entity = gmsh.model.addDiscreteEntity(2)
    gmsh.model.mesh.addNodes(2, entity, tag[used].tolist(), points[used].ravel().tolist())
    gmsh.model.mesh.addElementsByType(entity, 2, [], tag[surface].ravel().tolist())
    loop = gmsh.model.geo.addSurfaceLoop([entity])
    gmsh.model.geo.addVolume([loop])
    gmsh.model.geo.synchronize()
    gmsh.model.mesh.generate(3)
    node_tags, coordinates, _ = gmsh.model.mesh.getNodes()
    _, cell_nodes = gmsh.model.mesh.getElementsByType(4)
    version = gmsh.option.getString("General.Version")
    gmsh.finalize()

    coordinates = coordinates.reshape(-1, 3)
    index = np.full(int(node_tags.max()) + 1, -1, dtype=np.int64)
    kept = node_tags <= len(used)
    index[node_tags[kept].astype(np.int64)] = used[node_tags[kept].astype(np.int64) - 1]
    # The surface must come back unchanged.
    assert np.array_equal(coordinates[kept], points[index[node_tags[kept].astype(np.int64)]])
    new = ~kept
    index[node_tags[new].astype(np.int64)] = len(points) + np.arange(new.sum())
    cells = index[cell_nodes.astype(np.int64)].reshape(-1, 4)
    assert cells.min() >= 0
    return np.vstack([[[0.0, 0.0, 0.0]], coordinates[new]]), cells, version


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("problem", choices=sorted(PROBLEMS))
    parser.add_argument("k", type=int, choices=[100, 40, 20, 10])
    parser.add_argument("--source-repo", default=os.environ.get("SWEEP_UNCOLLIDED"))
    parser.add_argument("--out")
    args = parser.parse_args()
    if not args.source_repo:
        parser.error("give --source-repo or set SWEEP_UNCOLLIDED "
                     "(clone of ragusa/sweep_uncollided)")
    geo, side, upper = PROBLEMS[args.problem]
    upper = np.array(upper)
    folder = os.path.join(args.source_repo, "xyz", geo, f"k_{args.k}")
    nodes = np.loadtxt(os.path.join(folder, "pt2xyz.txt"))
    bulk = np.loadtxt(os.path.join(folder, "el2pt.txt"), dtype=np.int64)
    bulk, bulk_volume = orient(nodes, bulk)

    outer = boundary_faces(bulk)
    in_hole = np.all(nodes[outer] <= side, axis=(1, 2))
    hole_faces = outer[in_hole][:, ::-1]  # outward for the near-source cube
    new_nodes, near, version = fill_hole(nodes, hole_faces, side)
    nodes = np.vstack([nodes, new_nodes])
    near, near_volume = orient(nodes, near)

    tets = np.vstack([bulk, near])
    outer = boundary_faces(tets)
    on_boundary = np.any(np.all(nodes[outer] == 0.0, axis=1)
                         | np.all(nodes[outer] == upper, axis=1), axis=1)
    assert on_boundary.all(), "the mesh has a boundary face inside the domain"
    centroid = nodes[near].mean(axis=1)
    assert np.all(centroid < side) and near_volume.min() > 0.0
    assert abs(near_volume.sum() - side**3) < 1.0e-10 * side**3
    total = (bulk_volume.sum() + near_volume.sum()) / upper.prod()
    # The stored coordinates are rounded to six decimals.
    assert abs(total - 1.0) < 1.0e-5, total

    if args.problem == "cube":
        blocks = np.r_[np.full(len(bulk), 1), np.full(len(near), 2)]
    else:
        # Regions of the benchmark from the centroids; the stored mesh must agree with them.
        blocks = kb.regions(nodes[tets].mean(axis=1)) + 1
        stored = np.loadtxt(os.path.join(folder, "el2at.txt"), dtype=np.int64)
        assert np.all(blocks[len(bulk):] == 1) and np.all(blocks[:len(bulk)] > 1)
        for block in (2, 3):
            assert len(np.unique(stored[blocks[:len(bulk)] == block])) == 1
        assert len(np.unique(stored)) == 2
    out = args.out or os.path.join(REPO, "meshes", f"pne_{args.problem}_k{args.k}.msh")
    os.makedirs(os.path.dirname(out), exist_ok=True)
    write_msh(out, nodes, tets, blocks)
    print(f"wrote {out}: {len(bulk)} cells of the paper's mesh, {len(near)} cells in the "
          f"near-source cube ({len(new_nodes) - 1} new nodes inside it), volume / domain "
          f"{total:.9f}, "
          f"Gmsh {version}")


if __name__ == "__main__":
    main()
